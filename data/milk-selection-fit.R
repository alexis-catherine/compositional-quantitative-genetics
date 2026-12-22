# Fits the milk model of the case study once and saves what
# response-to-selection.qmd needs. Takes about 10 minutes.
# Run from the book's folder: source("data/milk-selection-fit.R")
library(compQG)

# The simulated cows of the case study, with the same seed.
set.seed(2024)
parts <- c("fat", "prot", "lcts", "water")
ped <- simulate_pedigree(n_gen = 4, n_per_gen = 500, n_sires = 25,
                         dams_per_sire = 8)
truth <- comp_params(c(fat = 0.040, prot = 0.033, lcts = 0.048,
                       water = 0.879),
                     h2 = 0.35, var_amount = 0.02, structure = "pleio")
milk <- simulate_comp(ped, truth)
breeding_values <- attr(milk, "breeding_values")   # known only in simulations

herds <- sprintf("H%02d", 1:40)
milk$herd <- sample(herds, nrow(milk), replace = TRUE)
Z <- comp_ilr(milk[parts], truth$basis)
herd_eff <- MASS::mvrnorm(40, rep(0, 3), 0.15 * truth$VR)
rownames(herd_eff) <- herds
Y <- comp_ilr_inv(Z + herd_eff[milk$herd, ], truth$basis)
milk[parts] <- round(100 * Y, 2)

gen <- ped$gen[match(milk$animal, ped$animal)]
milk$birth_year <- 2015 + gen + sample(0:1, nrow(milk), replace = TRUE)
names(milk)[names(milk) == "animal"] <- "cow_id"
ped[is.na(ped)] <- "0"
ped <- ped[c("animal", "sire", "dam")]

# The case study's short first try, kept so that the random numbers of the
# long run match it.
fit0 <- fit_comp_animal(milk, parts, ped, id = "cow_id",
                        covariates = "birth_year", random = "herd",
                        nitt = 1000, burnin = 500, thin = 1)
fit <- fit_comp_animal(milk, parts, ped, id = "cow_id",
                       covariates = "birth_year", scale_covariates = TRUE,
                       random = "herd",
                       nitt = 43000, burnin = 3000, thin = 40)

# One list per variance component, one 3 x 3 matrix per posterior draw.
draws_of <- function(term) {
  V <- fit$model$VCV
  V <- V[, sub(".*\\.", "", colnames(V)) == term]
  lapply(seq_len(nrow(V)), function(i) matrix(V[i, ], 3))
}
newest <- gen == 4
saveRDS(list(cows = data.frame(milk[newest, ], row.names = NULL),
             breeding_values = breeding_values[newest, ],
             G = draws_of("animal"), H = draws_of("herd"),
             R = draws_of("units"),
             basis = fit$basis, truth = unclass(truth)),
        "data/milk-selection.rds")
