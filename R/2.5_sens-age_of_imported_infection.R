library(deSolve)
library(dplyr)
library(reshape2)
library(ggplot2)
library(tidytable)
library(cowplot)
library(dplyr)
library(beepr)
library(fields)
library(rootSolve)
library(patchwork)

source("R/0_helper-functions.R")
source("R/0_SIR-age-functions.R")

#### MODEL SETUP ---------------------------------------------------------------
source("R/2.1_setup-WAIFW.R") # this will add waifw to environment, which is list of WAIFW matrices to test
n_waifw = length(waifw)

compartments = c("S", "I", "R")

R0 <- 17
paras = c(mu = 1/80, N = 500000, beta1 = 0,
          gamma = 365/14, delta = 0, p = 0, phi = 1) # delta = 1e-4
paras["beta0"]  = (paras["gamma"] + paras["mu"])*R0

fert = rep(paras["mu"], length(age_classes))
mort = rep(paras["mu"], length(age_classes))

#### GET R0 VALUES FOR EACH WAIFW ----------------------------------------------
stable_age = findStableStruct(age_classes, mort, fert, 1/52)$stable.age

scalars = data.frame(waifw_id = 1:5, scalar = NA, diff = NA)
for(i in 1:length(waifw)){
  o = optimize(f = find_scalar, tol = 1e-8, interval = c(0, 100), R0 = R0,
               waifw = waifw[[i]], S = stable_age, beta0 = paras["beta0"], 
               gamma = paras["gamma"],  mu = paras["mu"], age_classes = age_classes, N = 1)
  print(get_Rt(waifw = waifw[[i]], S = stable_age, beta0 = paras["beta0"]*o$minimum, 
               gamma = paras["gamma"],  mu = paras["mu"], age_classes = age_classes, N = 1))
  scalars[i, 2:3] = c(o$minimum, o$objective)
}

# create a list of parameters for 
paras_all = lapply(1:5, function(i){paras_tmp = paras; paras_tmp["beta0"] = paras_tmp["beta0"]*scalars[i,2]; return(paras_tmp)})
paras_all_noimport = lapply(1:5, function(i){paras_tmp = paras; paras_tmp["beta0"] = paras_tmp["beta0"]*scalars[i,2]; return(paras_tmp)})

#### LOAD PRIOR SIMULATION RESULTS ---------------------------------------------
susc_after_release_long_full = readRDS("data/output-data/susc_after_release_long.rds")
rt_after_release_full_long = readRDS("data/output-data/rt_after_release_long.rds")

honeymoon_period = rt_after_release_full_long %>%
  filter(Rt > 1) %>%
  mutate(min_time = min(time), .by = c("waifw_id", "start_vax", "release_vax")) %>%
  filter(time == min_time) %>%
  select(-min_time)

# now calculate betahat/beta at each of these points
# assuming a different initial infected individual
#' @param x vector of all age-structured states, arranged by agegroup and compartment
#' (ie youngest S, I, R to oldest S, I, R)
#' @param waifw waifw matrix
#' @param beta waifw-specific transmission rate (ie after R0 standardization)
calc_betahat = function(x, waifw, beta, age_classes, compartments, 
                        age_to_introduce_i = 5){
  nage = length(age_classes)
  ncomp = length(compartments)
  x_mat = matrix(x, ncol = ncomp, nrow = nage, 
                 dimnames = list(age_classes, compartments), 
                 byrow = TRUE)
  x_mat[which(age_classes == age_to_introduce_i), "I"] = 1
  x_mat[which(age_classes == age_to_introduce_i), "R"] = x_mat[which(age_classes == age_to_introduce_i), "R"] - 1
  N = sum(x_mat)
  tot_I = sum(x_mat[, "I"])
  tot_S = sum(x_mat[, "S"])
  lambda = waifw %*% (beta/N * x_mat[, "I"])
  beta_hat = sum(lambda * x_mat[, "S"])/ ((tot_I * tot_S)/N)
  return(beta_hat)
}

chosen_start_vax = round(c(0.95), 3)
chosen_release_vax = round(seq(0, 0.9, 0.1),3)
init_i_ages = c(1:15, 25, 50)

# loop over all start_vax, release_vax, waifws, and age to introduce i
# for now only when Re crosses 1 (i.e. at honeymoon time)
betahat_initI_sensitivity = expand.grid(
  start_vax = chosen_start_vax, 
  release_vax = chosen_release_vax, 
  waifw_id = 2:length(waifw), 
  init_i_age = init_i_ages
) %>%
  left_join(honeymoon_period %>% rename(honeymoon_time = time) %>% 
              mutate(start_vax = round(start_vax, 3), 
                     release_vax = round(release_vax,3))) %>%
  mutate(beta_hat = 0) %>% 
  arrange(start_vax, release_vax) %>% 
  mutate(row_id = seq_len(n()))

for(sv in 1:length(chosen_start_vax)){
  x_lvl1 = susc_after_release_long_full %>% 
    filter(start_vax == chosen_start_vax[sv], variable != "BH")
  rslts_lvl1 = betahat_initI_sensitivity %>% 
    filter(start_vax == chosen_start_vax[sv])
  for(rv in 1:length(chosen_release_vax)){
    print(chosen_release_vax[rv])
    x_lvl2 = x_lvl1 %>% 
      filter(round(release_vax,3) == chosen_release_vax[rv])
    rslts_lvl2 = rslts_lvl1 %>% 
      filter(round(release_vax,3) == chosen_release_vax[rv])
    for(w in 2:length(waifw)){
      tmp_t = rslts_lvl2 %>% 
        filter(waifw_id == w) %>% 
        pull(honeymoon_time) %>% 
        unique()
      x_lvl3 = x_lvl2 %>% 
        filter(time == tmp_t)
      rslts_lvl3 = rslts_lvl2 %>% 
        filter(waifw_id == w)
      for(a in 1:length(init_i_ages)){
        rslts_indx = 
          rslts_lvl3 %>%
          filter(init_i_age == init_i_ages[a]) %>%
          pull(row_id)
        betahat_initI_sensitivity[rslts_indx, "beta_hat"] = 
          calc_betahat(x = x_lvl3$value, 
                       waifw = waifw[[w]], 
                       beta = paras_all[[w]]["beta0"], 
                       age_classes, 
                       compartments, 
                       age_to_introduce_i = init_i_ages[a]
          )
      }
    }
  }
}

# plot betahat/beta at honeymoon time period
p1 = betahat_initI_sensitivity %>% 
  filter(init_i_age < 20) %>%
  mutate(waifw_id = factor(waifw_id, levels = c(1, 5, 4, 2, 3))) %>%
  ggplot(aes(x = release_vax, y = init_i_age)) + 
  geom_tile(aes(fill = beta_hat/paras["beta0"])) + 
  # geom_contour(aes(z = beta_hat/paras["beta0"]), breaks = c(1), color = "black") + 
  facet_grid(cols = vars(waifw_id), labeller = labeller(waifw_id = waifw_labs)) + 
  scale_fill_gradient2(low = "#1B7837", mid = "#EAEAEA", high = "#C51B7D",
                       midpoint = 1, breaks = c(0.2, 0.6, 1, 1.4),
                       name = expression(hat(beta)(t)/beta)) +
  scale_x_continuous(breaks = seq(0, 9, 0.3), label = scales::percent, name = "post-decline immunization", expand = c(0,0)) +
  scale_y_continuous(name = "age of imported infection", expand = c(0,0)) +
  theme_bw(base_size = 7) + 
  theme(legend.position = "bottom", 
        strip.background = element_blank())

# get betahat over beta over the full timeperiod of susceptible accumulation
chosen_import_times = seq(0, 10, 0.25)
betahat_initI_sensitivity_overtime = expand.grid(
  start_vax = chosen_start_vax, 
  release_vax = chosen_release_vax, 
  waifw_id = 2:length(waifw), 
  init_i_age = init_i_ages, 
  import_time = chosen_import_times
) %>%
  mutate(beta_hat = 0) %>% 
  arrange(start_vax, release_vax) %>% 
  mutate(row_id = seq_len(n()))

for(sv in 1:length(chosen_start_vax)){
  x_lvl1 = susc_after_release_long_full %>% 
    filter(start_vax == chosen_start_vax[sv], variable != "BH")
  rslts_lvl1 = betahat_initI_sensitivity_overtime %>% 
    filter(start_vax == chosen_start_vax[sv])
  for(rv in 1:length(chosen_release_vax)){
    print(chosen_release_vax[rv])
    x_lvl2 = x_lvl1 %>% 
      filter(round(release_vax,3) == chosen_release_vax[rv])
    rslts_lvl2 = rslts_lvl1 %>% 
      filter(round(release_vax,3) == chosen_release_vax[rv])
    for(w in 2:length(waifw)){
      for(t in 1:length(chosen_import_times)){
        x_lvl3 = x_lvl2 %>% 
          filter(time == chosen_import_times[t])
        rslts_lvl3 = rslts_lvl2 %>% 
          filter(waifw_id == w, import_time == chosen_import_times[t])
        for(a in 1:length(init_i_ages)){
          rslts_indx = 
            rslts_lvl3 %>%
            filter(init_i_age == init_i_ages[a]) %>%
            pull(row_id)
          betahat_initI_sensitivity_overtime[rslts_indx, "beta_hat"] = 
            calc_betahat(x = x_lvl3$value, 
                         waifw = waifw[[w]], 
                         beta = paras_all[[w]]["beta0"], 
                         age_classes, 
                         compartments, 
                         age_to_introduce_i = init_i_ages[a]
            )
        }
      }
    }
  }
}

release_vax_to_plot = round(seq(0, 0.8, 0.2),2)
init_i_to_plot = c(2, 5, 10)

init_i_labs = paste("initial infected\nindividual of age", init_i_to_plot)
names(init_i_labs) = init_i_to_plot

p2 = betahat_initI_sensitivity_overtime %>% 
  filter(init_i_age %in% init_i_to_plot, round(release_vax,2) %in% release_vax_to_plot) %>%
  mutate(waifw_id = factor(waifw_id, levels = c(1, 5, 4, 2, 3))) %>%
  ggplot(aes(x = import_time, y = beta_hat/paras["beta0"], color = as.factor(release_vax))) + 
  geom_hline(yintercept = 1, lwd = 0.5) +
  geom_line(lwd = 0.5) + 
  geom_point(data = betahat_initI_sensitivity%>% 
               filter(init_i_age %in% init_i_to_plot, round(release_vax,2) %in% release_vax_to_plot),
             aes(x = honeymoon_time), size = 1.75) + 
  facet_grid(cols = vars(waifw_id), rows = vars(init_i_age), switch = "y",
             labeller = labeller(waifw_id = waifw_labs, init_i_age = init_i_labs)) + 
  scale_color_manual(values = RColorBrewer::brewer.pal(length(release_vax_to_plot) + 1, "Greys")[-1], 
                     name = "post-decline\nimmunization", labels = paste0(release_vax_to_plot*100, "%")) +
  scale_x_continuous(expand = c(0,0), breaks = seq(0,10,2), 
                     labels = c(" 0", "2", "4", "6", "8", "10  "),
                     name = "time of importation\n(in years since immunization decline)") + 
  scale_y_log10(name = expression(hat(beta)(t)/beta)) +
  theme_bw(base_size = 7) + 
  theme(#legend.position = "bottom", 
        panel.grid.minor = element_blank(),
        strip.background = element_blank(), 
        strip.placement = "outside",
        )

plot_grid(p1 + theme(legend.position = "right"), p2, ncol = 1, rel_heights = c(0.3, 0.75), align = "v", axis = "lr", 
          labels = c("A", "B"), label_size = 8)
ggsave("figures/betahat_sens_age_of_imported_infection.pdf", width = 7, height = 6.5)


# values for text
betahat_initI_sensitivity %>% 
  filter(release_vax == 0.2, init_i_age == 5) %>% 
  mutate(beta_hat_rel = beta_hat/paras["beta0"])

betahat_initI_sensitivity %>% 
  filter(init_i_age == 10, waifw_id == 3) %>%  # peak at age 10
  mutate(beta_hat_rel = beta_hat/paras["beta0"])
