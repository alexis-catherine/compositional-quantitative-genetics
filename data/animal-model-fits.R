# Fits the two models in the animal model chapter and saves them with their
# summaries, so that the chapter renders in seconds. Takes about 20 minutes;
# the chapter itself does not run it. Run from the book folder:
#   Rscript data/animal-model-fits.R

library(compcore)
library(compQG)

# The simulated colony, as in the chapter
set.seed(1)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 400, n_sires = 40)
truth <- comp_params(c(neut = 0.50, lymph = 0.30, mono = 0.15, eos = 0.05),
                     h2 = 0.3, structure = "pleio")
mice <- simulate_comp(ped, truth, phenotyped = ped$animal[ped$gen > 0])
parts <- c("neut", "lymph", "mono", "eos")

mice$litter <- ped$dam[match(mice$animal, ped$animal)]
mice$age <- round(runif(nrow(mice), 3, 24), 1)

age_shift <- c(neut = 0.03, lymph = -0.03, mono = 0, eos = 0)
litters <- unique(mice$litter)
litter_shift <- matrix(rnorm(4 * length(litters), sd = 0.25), ncol = 4,
                       dimnames = list(litters, parts))

shift <- outer(mice$age, age_shift) + litter_shift[mice$litter, ]
mice[parts] <- closure(as.matrix(mice[parts]) * exp(shift))

# With litter
set.seed(2)
fit <- fit_comp_animal(mice, parts, ped,
                       covariates = "age", random = "litter",
                       nitt = 63000, burnin = 3000, thin = 60)

# Without litter
set.seed(2)
fit_no_litter <- fit_comp_animal(mice, parts, ped, covariates = "age",
                                 nitt = 63000, burnin = 3000, thin = 60)

# Summaries
s <- compQG(fit, seed = 1)
s_all <- compQG(fit, seed = 1, fixed_variance = "include")
s_no_litter <- compQG(fit_no_litter, seed = 1)

saveRDS(list(mice = mice, fit = fit, s = s, s_all = s_all,
             s_no_litter = s_no_litter),
        "data/animal-model-fits.rds", compress = "xz")
