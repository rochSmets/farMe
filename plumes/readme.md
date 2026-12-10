
/model : Fable <- Opus <- Sonnet
/effort : 


# ToDo
  the nb `plumes.ipynb` is the only nb to play with, calling various scripts
[ ] everything in `misc.py` should be removed... as it only use a 1level-1patch hierarchy
[ ] in the same way `plot_plumes.py` should also be removed for the same reasons
[ ] dont keep any local calculation of Az : this should be soon merged
[ ] `plot_density_flux.py` should be used in the nb to plot a scalar hierarchy at a single time (stored in a `h` var)
[ ] `radial_histogram.py` is the scripts that calculate an histogram from a given hierarchy 
[ ] `plot_radial_histogram.py` is the scripts that plots the histo just calculated above

# Plots
[ ] make sure the getAz is merged and works


# Histograms
[ ] first task is to be able to make an histogram from a hierarchy
  -> test this fonction in building an histogram from a density hierarchy


# Hierarchies (to be tested on multi-levels, multi-patches)
[ ] calculate the hierarchy JxB : magnetic force density on the ions
[ ] calculate the hierarchy grad P : magnetic force density on the ions
  -> this is the total pressure
[ ] calculate the ion pressure : already done ? if not, needs a PR
  -> has to be applied to both main and back, that is whatever population
  -> pressure is additive, so p_i = p_m + p_b
[ ] make sure we can calculate the gradient of a scalar hierarchy
