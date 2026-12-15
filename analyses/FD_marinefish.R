# Run the Functional decomposition for Marine fish
# first test on 15/12/2026
# based on data published in:
#   https://doi.org/10.1038/s41598-019-53998-2
# so far :
#   HFI is replaced by Fishing pressure only
#   Precipitation is replaced by chlorophyll a (primary production) / or salinity?
#   only 7 traits for fish, all quantitative
#   observations are aggregated on a 0.25 degree grid and 10 years
#   possibility to get raw observation data at the scale of fishing operation
#   species traits are disaggregated per large marine ecosystems
#     = different values for the same species in different seas
#     but it shouldn't really matter for CWM (minimal change)
#
# 0. Load data -----------------------------------------------------------------
library(sf)
sf_use_s2(FALSE) # avoid issue with s2
library(ggplot2)
library(mgcv) #bam()
library(gratia) #data_slice()

datafolder <- here::here("data", "marine-fish")

# https://gis.ices.dk/shapefiles/ICES_ecoregions.zip
chull_seas <- sf::st_read(
  file.path(datafolder, "ICES_ecoregions_20171207_erase_ESRI.shp")
)
# merge the seas
# union_seas <- sf::st_union(chull_seas)
# sf::st_write(union_seas, file.path(datafolder, "ICES_ecoregions_merged.gpkg"))
union_seas <- sf::st_read(file.path(datafolder, "ICES_ecoregions_merged.gpkg"))

# Data from : https://doi.org/10.5061/dryad.ttdz08kt8
#   Caution: different trait for different Large Marine Ecoregion
# load observation data
obs <- read.csv(file.path(datafolder, "Labu.csv"), row.names = 1)
names(obs) <- gsub("\\.", " ", names(obs))

# select only observation in Europe
coo <- read.csv(file.path(datafolder, "Coordinates.csv"), row.names = 1)
pt_coo <- st_as_sf(
  coo,
  coords = c("Long", "Lat"),
  crs = "EPSG:4326"
)
pt_seas <- st_join(pt_coo, chull_seas)
in_eu <- !is.na(pt_seas$Ecoregion)
# with bbox (less precise)
# in_eu <- coo$Lat > 30 & coo$Lat < 80 & coo$Long > -20 & coo$Long < 50

# plot(coo[in_eu, ])
obs <- obs[in_eu, ]
pt_coo <- pt_coo[in_eu, ]
# remove species not seen in Europe
obs <- obs[, colSums(obs) > 0]
# dim(obs)
# 4652 1230

# load trait data
trait <- read.csv(file.path(datafolder, "Qtrait.csv"), row.names = 1)
trait <- trait[match(colnames(obs), rownames(trait)), ]


### 1. Calculate SFI -----------------------------------------------------------
# compute distance matrix among traits
# as all traits are continuous, Euclidean distance would do the same
# but keep Gower for consistency
# important to standardize, as traits have different units
mat.dist <- cluster::daisy(
  trait,
  metric = "gower",
  stand = TRUE
) |>
  as.matrix()

data_sfi <- data.frame(
  species = row.names(trait),
  sfi = apply(mat.dist, 1, mean)
)

### 2. Calculate SAI: species abundance index ----------------------------------
# or SOI with occurrence but here data has no temporal repetition
# let's start with SAI:
data_sai <- apply(obs, 2, mean)

# return the mean of occurence frequency
occ <- apply(obs > 0, 2, as.numeric)
# might need multiple years, replicates among sites

### 3. Calculate SRI -----------------------------------------------------------
# calculated using atlas in Godet et al. 2015,
# here using convex hull (minimum polygon encompassing all sites of occurence)

fish_convh <- st_convex_hull(st_union(pt_coo))
fish_convh_inter <- st_intersection(fish_convh, union_seas)
tot_area <- as.numeric(st_area(fish_convh_inter))

COD_convh <- st_convex_hull(st_union(pt_coo[obs$`Gadus morhua_21` > 0, ], ))


# calculate for all species
sri <- apply(
  obs,
  2,
  function(x) {
    spch <- st_convex_hull(st_union(pt_coo[x > 0, ]))
    spch_inter <- st_intersection(spch, union_seas)
    sp_sri <- as.numeric(st_area(spch_inter)) / tot_area
    return(sp_sri)
  }
)

data_sri <- do.call(rbind, sri)

### 4. Merge the three indices -------------------------------------------------
sxi <- cbind(data_sfi, data_sai, data_sri)
names(sxi)[3] <- "sai"

test_multicor <- round(cor(na.omit(sxi[, 2:4])), 3)
get_upper_tri <- function(test_multicor) {
  test_multicor[lower.tri(test_multicor)] <- NA
  return(test_multicor)
}
test_multicor <- get_upper_tri(test_multicor)
test_multicor <- reshape2::melt(test_multicor, na.rm = TRUE)
ggplot(data = test_multicor, aes(Var2, Var1, fill = value)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(
    low = "blue",
    high = "red",
    mid = "white",
    midpoint = 0,
    limit = c(-1, 1),
    space = "Lab",
    name = "Pearson\nCorrelation"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 1, size = 12, hjust = 1),
    axis.title = element_blank()
  ) +
  geom_text(aes(Var2, Var1, label = value), color = "black", size = 4) +
  coord_fixed()

ggplot(sxi) +
  geom_point(aes(x = sri, y = sfi))
ggplot(sxi) +
  geom_point(aes(x = sai, y = sfi))
ggplot(sxi) +
  geom_point(aes(x = sri, y = sai))

write.csv(sxi, "outputs/sxi_marinefish.csv", row.names = FALSE)

### 5. CWM and CM: community (weighted) mean -----------------------------------

# obs are relative abundance # table(rowSums(obs))
cwm <- as.matrix(obs) %*% as.matrix(sxi[, 2:4])
colnames(cwm) <- paste0("cwm_", colnames(cwm))
# relative occurrence
occ <- as.matrix(obs > 0) / rowSums(obs > 0)
cm <- as.matrix(occ) %*% as.matrix(sxi[, 2:4])
colnames(cm) <- paste0("cm_", colnames(cm))

cwm_cm <- cbind(cwm, cm)

ggplot(cwm_cm) +
  geom_point(aes(x = cwm_sri, y = cm_sri))

### Explanatory variables
env <- read.csv(file.path(datafolder, "Renv.csv"), row.names = 1)
env <- env[in_eu, ]
# row.names(env) == row.names(cwm_cm)
cwm_cm_hfi <- cbind(cwm_cm, env, coo[in_eu, ])
write.csv(
  cwm_cm_hfi,
  "outputs/community_indices_marinefish.csv",
  row.names = TRUE
)

### 6. GAMs --------------------------------------------------------------------
cwm_cm_hfi <- read.csv(
  "outputs/community_indices_marinefish.csv",
  row.names = 1
)
# names(cwm_cm_hfi)
# Fishing : fishing pressure from Halpern et al. kind of HFI
# SBT: sea bottom temperature, kind of bio01
# SBT_var: sea bottom temperature coefficient of variation, kind of bio04
# Chl: chlorophyll a - primary production, replace bio12
# Chl_var : annual variation in chlorophyll a, replace bio15
# SBS: Sea bottom salinity (not explored yet)
# Long, Lat: coordinates in WGS84, would be best if projected for Euclidean distance

test_multicor <- round(
  cor(na.omit(cwm_cm_hfi[, c(
    "Fishing",
    "SBT",
    "SBT_var",
    "Chl",
    "Chl_var",
    "SBS"
  )])),
  3
)
get_upper_tri <- function(test_multicor) {
  test_multicor[lower.tri(test_multicor)] <- NA
  return(test_multicor)
}
test_multicor <- get_upper_tri(test_multicor)
test_multicor <- reshape2::melt(test_multicor, na.rm = TRUE)
ggplot(data = test_multicor, aes(Var2, Var1, fill = value)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(
    low = "blue",
    high = "red",
    mid = "white",
    midpoint = 0,
    limit = c(-1, 1),
    space = "Lab",
    name = "Pearson\nCorrelation"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 1, size = 12, hjust = 1),
    axis.title = element_blank()
  ) +
  geom_text(aes(Var2, Var1, label = value), color = "black", size = 4) +
  coord_fixed()

#### Run the analysis

# get a first look over the relationship
ggplot(cwm_cm_hfi) +
  geom_point(aes(y = cm_sfi, x = Fishing))
ggplot(cwm_cm_hfi) +
  geom_point(aes(y = cm_sai, x = Fishing))
ggplot(cwm_cm_hfi) +
  geom_point(aes(y = cm_sri, x = Fishing))

# check distribution of the response
ggplot(cwm_cm_hfi) +
  geom_histogram(aes(x = cm_sfi))
ggplot(cwm_cm_hfi) +
  geom_histogram(aes(x = cm_sai))
ggplot(cwm_cm_hfi) +
  geom_histogram(aes(x = cm_sri))

#### SFI
formula_gam <- "cm_sfi ~ s(Fishing,k=4) + s(SBT,k=4) + s(SBT_var,k=4) + s(Chl,k=4) + s(Chl_var,k=4)"
formula_full <- paste(
  formula_gam,
  sep = " + ",
  "te(Long,Lat,bs='tp',fx=TRUE,k=10)"
)
global_mod_sfi_gauss <- bam(
  as.formula(formula_full),
  data = cwm_cm_hfi
)

summary(global_mod_sfi_gauss)
gam.check(global_mod_sfi_gauss) # seems that variance is stable but gaussian assumptium not the best choice, res vs. fitted is fine
plot(global_mod_sfi_gauss, residuals = TRUE) # almost linear increase (first plot) of sfi with hfi

global_mod_sfi_gamma <- bam(
  as.formula(formula_full),
  family = Gamma(link = log),
  data = cwm_cm_hfi
)

summary(global_mod_sfi_gamma)
gam.check(global_mod_sfi_gamma) # no big improvement compare to gaussian -> stay with gaussian to start as more easy to interpret
plot(global_mod_sfi_gamma, residuals = TRUE)

# try with polynomials for hfi to interpret more easily the relationship SFI vs. HFI
formula_gam <- "cm_sfi ~ Fishing + I(Fishing^2) + s(SBT,k=4) + s(SBT_var,k=4) + s(Chl,k=4) + s(Chl_var,k=4)"
formula_full <- paste(
  formula_gam,
  sep = " + ",
  "te(Long,Lat,bs='tp',fx=TRUE,k=10)"
)
global_mod_sfi_gauss <- bam(
  as.formula(formula_full),
  data = cwm_cm_hfi
)

summary(global_mod_sfi_gauss)
gam.check(global_mod_sfi_gauss)
plot(global_mod_sfi_gauss, residuals = TRUE)


ds <- data_slice(
  global_mod_sfi_gauss,
  Fishing = evenly(Fishing, n = 100)
)
fv <- fitted_values(global_mod_sfi_gauss, data = ds)
ggplot(fv, aes(x = Fishing, y = .fitted)) +
  geom_point(
    data = cwm_cm_hfi,
    mapping = aes(y = cm_sfi),
    size = 0.5
  ) +
  geom_function(
    fun = function(x) {
      summary(global_mod_sfi_gauss)$p.coeff[1] +
        x * summary(global_mod_sfi_gauss)$p.coeff[2] +
        x^2 * summary(global_mod_sfi_gauss)$p.coeff[3] +
        x^3 * summary(global_mod_sfi_gauss)$p.coeff[4]
    },
    colour = "blue",
    xlim = c(0, 50)
  )

# there is a small decrease for very low of hfi, perhaps we can use exp or piecewise, to check

#### SAI
formula_gam <- "cm_sai ~ s(Fishing,k=4) + s(SBT,k=4) + s(SBT_var,k=4) + s(Chl,k=4) + s(Chl_var,k=4)"
formula_full <- paste(
  formula_gam,
  sep = " + ",
  "te(Long,Lat,bs='tp',fx=TRUE,k=10)"
)
global_mod_sai_gauss <- bam(
  as.formula(formula_full),
  data = cwm_cm_hfi
)

summary(global_mod_sai_gauss)
gam.check(global_mod_sai_gauss)
plot(global_mod_sai_gauss, residuals = TRUE)


formula_gam <- "cm_sai ~ Fishing + I(Fishing^2) + I(Fishing^3) + s(SBT,k=4) + s(SBT_var,k=4) + s(Chl,k=4) + s(Chl_var,k=4)"
formula_full <- paste(
  formula_gam,
  sep = " + ",
  "te(Long,Lat,bs='tp',fx=TRUE,k=10)"
)
global_mod_sai_gauss <- bam(
  as.formula(formula_full),
  data = cwm_cm_hfi
)

summary(global_mod_sai_gauss)
gam.check(global_mod_sai_gauss)
plot(global_mod_sai_gauss, residuals = TRUE)

ds <- data_slice(global_mod_sai_gauss, Fishing = evenly(Fishing, n = 100))
fv <- fitted_values(global_mod_sai_gauss, data = ds)
ggplot(fv, aes(x = Fishing, y = .fitted)) +
  geom_point(
    data = cwm_cm_hfi,
    mapping = aes(y = cm_sai),
    size = 0.5
  ) +
  geom_function(
    fun = function(x) {
      summary(global_mod_sai_gauss)$p.coeff[1] +
        x * summary(global_mod_sai_gauss)$p.coeff[2] +
        x^2 * summary(global_mod_sai_gauss)$p.coeff[3] +
        x^3 * summary(global_mod_sai_gauss)$p.coeff[4]
    },
    colour = "blue",
    xlim = c(0, 50)
  )


#### SRI
formula_gam <- "cm_sri ~ s(Fishing,k=4) + s(SBT,k=4) + s(SBT_var,k=4) + s(Chl,k=4) + s(Chl_var,k=4)"
formula_full <- paste(
  formula_gam,
  sep = " + ",
  "te(Long, Lat, bs='tp', fx=TRUE, k=10)"
)
global_mod_sri_gauss <- bam(
  as.formula(formula_full),
  data = cwm_cm_hfi
)
summary(global_mod_sri_gauss)
gam.check(global_mod_sri_gauss)
plot(global_mod_sri_gauss, residuals = TRUE)


formula_gam <- "cm_sri ~ Fishing + I(Fishing^2) + I(Fishing^3) + s(SBT,k=4) + s(SBT_var,k=4) + s(Chl,k=4) + s(Chl_var,k=4)"
formula_full <- paste(
  formula_gam,
  sep = " + ",
  "te(Long,Lat,bs='tp',fx=TRUE,k=10)"
)
global_mod_sri_gauss <- bam(
  as.formula(formula_full),
  data = cwm_cm_hfi
)

summary(global_mod_sri_gauss)
gam.check(global_mod_sri_gauss)
plot(global_mod_sri_gauss, residuals = TRUE)

ds <- data_slice(global_mod_sri_gauss, Fishing = evenly(Fishing, n = 100))
fv <- fitted_values(global_mod_sri_gauss, data = ds)
ggplot(fv, aes(x = Fishing, y = .fitted)) +
  geom_point(
    data = cwm_cm_hfi,
    mapping = aes(y = cm_sri),
    size = 0.5
  ) +
  geom_function(
    fun = function(x) {
      summary(global_mod_sri_gauss)$p.coeff[1] +
        x * summary(global_mod_sri_gauss)$p.coeff[2] +
        x^2 * summary(global_mod_sri_gauss)$p.coeff[3] +
        x^3 * summary(global_mod_sri_gauss)$p.coeff[4]
    },
    colour = "blue",
    xlim = c(0, 50)
  )
