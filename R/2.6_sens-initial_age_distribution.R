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

start_vax = c(0.95)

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

#### DEFINE PRE-VACCINATION INITIAL CONDITIONS TO CONSIDER ---------------------

#' @param start_vax proportion vaccinated
#' @param N population size in each age group
#' @param shape string defining the immunity shape: "flat", "tilt", or "cohort"
#'   flat: susceptible prop in each group = 1-start_vax
#'   tilt: entire susceptible distribution tilts toward young or old
#'   cohort: cohort of susceptible individuals at defined age groups
#' @param direction 1 if there is more susceptibility among older
#'   (and so more immunity among younger); -1 for the reverse
#' @param s_change_tol largest relative change in any susceptible class from baseline
#' @param age_classes vector of upper limit on each age bin
#' @param bin_widths vector of width of each bin
#' @param cohort_lwrage specifies the lower bound of the cohort
#' @param cohort_uprage specifies the upper bound of the cohort
reshape_immunity = function(start_vax, N, shape = "flat",
                            age_classes = NULL, bin_widths = NULL,
                            direction = 1, s_change_tol = 0.05,
                            cohort_lwrage = NULL, cohort_uprage = NULL
                            ){
  n_ageclasses = length(age_classes)
  total_S = sum(N)*(1-start_vax)
  age_dist = N/sum(N)
  flat_S = total_S * age_dist
  if(shape == "flat"){
    S = flat_S
  }
  else if(shape == "tilt"){
    mid = age_classes - bin_widths/2
    # score is linear in age; the sign makes direction = 1 give more
    # susceptibility in younger groups
    score = direction * mid
    # center at the susceptible-weighted mean so the tilt is roughly neutral overall
    centered = score - sum(age_dist * score)
    # scale so the most extreme group changes by s_change_tol (relative)
    scaled = centered / max(abs(centered))
    # tilt, then renormalize to preserve total S (population-level vax %)
    S = age_dist * (1 + s_change_tol * scaled)
    S = total_S * S / sum(S)
  }
  else if(shape == "cohort"){
    # find those that belong to the cohort
    in_cohort = age_classes >= cohort_lwrage & age_classes <= cohort_uprage
    # cohort bins sit at the maximum change in S
    S = flat_S
    S[in_cohort] = flat_S[in_cohort] * (1 + direction * s_change_tol)
    # all other bins share the compensation in proportion to their S,
    # which preserves total S (population-level vax %)
    S[!in_cohort] = flat_S[!in_cohort] *
      (total_S - sum(S[in_cohort])) / sum(flat_S[!in_cohort])
  }
  # now create data.frame with initial conditions to return
  if(any(S < 0)){return(NA)}
  if(any(N-S < 0)){return(NA)}
  ret = expand.grid(age = age_classes, 
              start_vax = start_vax, 
              variable = c("S", "I", "R")) %>%
    left_join(data.frame(age = age_classes, 
                         bin_width = bin_width, 
                         N = N)) %>%
    left_join(bind_rows(
      data.frame(variable = "S", age = age_classes, value = S),
      data.frame(variable = "I", age = age_classes, value = 0),
      data.frame(variable = "R", age = age_classes, value = N-S)
  ))
  return(ret)
}

tst_s_change_tol = seq(0.01, 0.15, 0.035)

# test a range of tilted immune profiles
tst_immune_profile_tilt = expand.grid(
  shape = "tilt", 
  direction = c(-1, 1), 
  s_change_tol = tst_s_change_tol, 
  nickname = "tilt"
) 

# test a range of cohorts
tst_immune_profile_cohort = expand.grid(
  shape = "cohort", 
  nickname = c("childhood", "adolescent", "middle age", "older age"), 
  direction = c(-1, 1), 
  s_change_tol = tst_s_change_tol
) %>% 
  left_join(data.frame(
    cohort_lwr = c(0, 15, 30, 55), 
    cohort_upr = c(10, 35, 60, 85), 
    nickname = c("childhood", "adolescent", "middle age", "older age")
  ))

tst_immune_profile = bind_rows(tst_immune_profile_cohort, tst_immune_profile_tilt) %>% 
  mutate(profile_id = seq_len(n()))

immune_profile = vector("list", nrow(tst_immune_profile))
for(i in 1:nrow(tst_immune_profile)){
  print(i)
  immune_profile[[i]] = reshape_immunity(
    start_vax, stable_age*paras["N"], shape = unlist(tst_immune_profile[i, "shape"]), 
    age_classes = age_classes, bin_widths = bin_width, 
    direction = unlist(tst_immune_profile[i, "direction"]), 
    cohort_lwrage = unlist(tst_immune_profile[i, "cohort_lwr"]), 
    cohort_uprage = unlist(tst_immune_profile[i, "cohort_upr"]),
    s_change_tol = unlist(tst_immune_profile[i, "s_change_tol"])
    )
}

immune_profile_all = bind_rows(immune_profile, .id = "profile_id") %>% 
  mutate(profile_id = as.integer(profile_id)) %>% 
  left_join(tst_immune_profile)

ggplot(immune_profile_all %>% filter(variable == "R"), 
       aes(x = age, y = value/N, color = nickname, group = profile_id)) + 
  geom_line() + 
  facet_grid(cols = vars(s_change_tol), rows = vars(nickname))

#### CALCULATE HONEYMOON TIME --------------------------------------------------
# i.e., simulate across the full range of release vax values
release_vax_full = seq(0, 0.8, 0.2)
nyears_postrelease = 20
chosen_dt = 1/52

# generate data.frame of simulations to run
# note: do not need to repeat for all WAIFWs because there are no new infections
tst_release_full = expand.grid(start_vax = start_vax, 
                               release_vax = release_vax_full, 
                               profile_id = seq_len(nrow(tst_immune_profile)))

susc_after_release_full = vector("list", nrow(tst_release_full))
for(i in 1:nrow(tst_release_full)){
  print(paste0("i: ", i, "/", nrow(tst_release_full)))
  tmp_start_vax = tst_release_full[i, "start_vax"]
  tmp_release_vax = tst_release_full[i, "release_vax"]
  tmp_profile_id = tst_release_full[i, "profile_id"]
  IC_manual = immune_profile_all %>% 
    filter(start_vax == tmp_start_vax, profile_id == tmp_profile_id) %>% 
    arrange(age)
  names_IC = paste(IC_manual$variable, IC_manual$age, sep = "_")
  IC_manual = IC_manual$value
  names(IC_manual) = names_IC
  susc_after_release_full[[i]] = run_ode(
    age_classes = age_classes, mort = mort, fert = fert, start_pop = paras["N"],
    compartments = compartments, dt = chosen_dt, waifw = waifw[[1]],
    vax_rates = c(tmp_release_vax), 
    IC_manual = IC_manual, max_t = nyears_postrelease, 
    params = paras_all_noimport[[1]],
    adjust_beta_flag = FALSE
  )
}
beep()

susc_after_release_long_full = bind_rows(susc_after_release_full, .id = "sim_id") %>%
  mutate(sim_id = as.integer(sim_id)) %>%
  left_join(tst_release_full %>% mutate(sim_id = seq_len(dplyr::n())))

rt_after_release_full = vector("list", length(waifw))
p_extinct_after_release_full = vector("list", length(waifw))
for(i in 2:length(waifw)){
  print(i)
  paras_tmp = paras_all_noimport[[i]]
  rt_after_release_full[[i]] = susc_after_release_long_full %>% 
    filter(variable == "S") %>%
    summarize(Rt = get_Rt(waifw = waifw[[i]], S = value, beta0 = paras_tmp["beta0"], gamma = paras_tmp["gamma"], 
                          N = paras_tmp["N"], age_classes = age_classes, mu = paras_tmp["mu"]), 
              .by = c("time", "start_vax", "release_vax", "profile_id"))
}

# calculate honeymoons
honeymoon_period = lapply(
  rt_after_release_full, 
  function(i){
    i %>%
      filter(Rt > 1) %>%
      mutate(min_time = min(time), .by = c("profile_id", "start_vax", "release_vax")) %>%
      filter(time == min_time) %>%
      select(-min_time)
  })
honeymoon_period = bind_rows(honeymoon_period, .id = "waifw_id")
            
# get original honeymoons
honeymoon_period_flat = readRDS("data/output-data/honeymoon_period_waifw.rds")

honeymoon_period = honeymoon_period %>% 
  rename(honeymoon_time = time) %>%
  left_join(honeymoon_period_flat %>% rename(honeymoon_time_flat = time) %>% select(-Rt)) %>% 
  left_join(tst_immune_profile) %>%
  mutate(abs_diff = honeymoon_time - honeymoon_time_flat, 
         pct_diff = (honeymoon_time - honeymoon_time_flat)/honeymoon_time_flat)

saveRDS(honeymoon_period, "data/output-data/honeymoon_period_immunitysens.rds")

#### SENSITIVITY OF BETA HAT TO IMMUNITY DISTRIBUTION --------------------------
chosen_start_vax = round(c(0.95), 3)
chosen_release_vax = round(0.2, 2)
init_i_ages = c(2, 5, 10)

honeymoon_period_sub  = honeymoon_period %>% 
  filter(s_change_tol %in% tst_s_change_tol[c(1,3,5)])

# loop over all start_vax, release_vax, waifws, and age to introduce i
# for now only when Re crosses 1 (i.e. at honeymoon time)
chosen_import_times = seq(0, 10, 0.25)
betahat_initI_sensitivity_overtime = expand.grid(
  start_vax = chosen_start_vax, 
  release_vax = chosen_release_vax, 
  waifw_id = 2:length(waifw), 
  init_i_age = init_i_ages, 
  profile_id = unique(honeymoon_period_sub$profile_id), 
  import_time = chosen_import_times
) %>%
  left_join(honeymoon_period_sub %>% 
              mutate(start_vax = round(start_vax, 3), 
                     release_vax = round(release_vax,3))) %>%
  mutate(beta_hat = 0) %>% 
  arrange(start_vax, release_vax) %>% 
  mutate(row_id = seq_len(n()))

for(sv in 1:length(chosen_start_vax)){
  x_lvl1 = susc_after_release_long_full %>% 
    filter(start_vax == chosen_start_vax[sv], variable != "BH", variable != "new_inf")
  rslts_lvl1 = betahat_initI_sensitivity_overtime %>% 
    filter(start_vax == chosen_start_vax[sv])
  for(rv in 1:length(chosen_release_vax)){
    x_lvl2 = x_lvl1 %>% 
      filter(round(release_vax,3) == chosen_release_vax[rv])
    rslts_lvl2 = rslts_lvl1 %>% 
      filter(round(release_vax,3) == chosen_release_vax[rv])
    for(w in 2:length(waifw)){
      print(w)
      for(p in  unique(honeymoon_period_sub$profile_id)){
        for(t in 1:length(chosen_import_times)){
          x_lvl3 = x_lvl2 %>% 
            filter(time == chosen_import_times[t], profile_id == p)
          rslts_lvl3 = rslts_lvl2 %>% 
            filter(waifw_id == w, profile_id == p, import_time == chosen_import_times[t])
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
}

saveRDS(betahat_initI_sensitivity_overtime, "data/output-data/betahat_immunitysens.rds")

#### PLOT RESULTS --------------------------------------------------------------
p1 = immune_profile_all %>%
  mutate(direction = ifelse(shape == "tilt", direction, direction*-1),
         nickname = factor(nickname, levels = c("tilt", "childhood", "adolescent", "middle age", "older age"))) %>%
  filter(s_change_tol %in% tst_s_change_tol[c(1,3,5)], variable == "R") %>%
  ggplot(aes(x = age, y = value/N, color = as.factor(s_change_tol*direction))) + 
  geom_line(lwd = 0.5) + 
  facet_grid(cols = vars(nickname)) +
  guides(color = guide_legend(nrow = 1)) +
  scale_color_manual(values = RColorBrewer::brewer.pal(7,"Greys")[2:7], 
                     name = "change in immunity", 
                     labels = paste0(sort(c(-1*tst_s_change_tol[c(1,3,5)],tst_s_change_tol[c(1,3,5)]))*100, "%")) +
  scale_y_continuous(name = "percent of age class immune", label = scales::percent) +
  theme_bw(base_size = 7) + 
  theme(legend.position = "bottom", 
        panel.grid = element_blank(),
        strip.background = element_blank())
p2 = honeymoon_period %>% 
  mutate(waifw_id = factor(waifw_id, levels = c(1, 5, 4, 2, 3)),
         nickname = factor(nickname, levels = c("tilt", "childhood", "adolescent", "middle age", "older age")),
         direction = ifelse(shape == "tilt", direction, direction*-1)) %>%
  filter(release_vax %in% c(0, 0.2, 0.4), waifw_id != 1) %>%
  ggplot(aes(x = direction*s_change_tol, y = abs_diff, color = as.factor(waifw_id))) + 
  geom_hline(yintercept = 0) +
  geom_line(aes(alpha = as.factor(release_vax), linetype = as.factor(release_vax))) + 
  geom_point(aes(alpha = as.factor(release_vax))) +
  facet_grid(cols = vars(nickname)) + 
  scale_alpha_manual(values = c(0.3, 1, 0.3), name = "post-decline immunization") + 
  scale_color_manual(values = c(RColorBrewer::brewer.pal(4, "Set1")), labels = waifw_labs, name = "WAIFW") +
  scale_linetype_manual(values = c("dotted", "solid", "longdash"), name = "post-decline immunization") +
  scale_x_continuous(name = "change in immunity", labels = scales::percent) +
  scale_y_continuous(name = "difference in honeymoon time, years\n(modified vs. equal immune distribution)") +
  theme_bw(base_size = 7) + 
  theme(legend.position = "none", 
        panel.grid.minor = element_blank(),
        strip.background = element_blank())
p3 = honeymoon_period %>% 
  mutate(waifw_id = factor(waifw_id, levels = c(1, 5, 4, 2, 3)), 
         nickname = factor(nickname, levels = c("tilt", "childhood", "adolescent", "middle age", "older age")),
         direction = ifelse(shape == "tilt", direction, direction*-1)) %>%
  filter(release_vax %in% c(0, 0.2, 0.4), waifw_id != 1) %>%
  ggplot(aes(x = direction*s_change_tol, y = pct_diff, color = as.factor(waifw_id))) + 
  geom_hline(yintercept = 0) +
  geom_line(aes(alpha = as.factor(release_vax), linetype = as.factor(release_vax))) + 
  geom_point(aes(alpha = as.factor(release_vax))) +
  facet_grid(cols = vars(nickname)) + 
  scale_alpha_manual(values = c(0.3, 1, 0.3), name = "post-decline immunization", labels = c("0%", "20%", "40%")) + 
  scale_color_manual(values = c(RColorBrewer::brewer.pal(4, "Set1")), labels = waifw_labs, name = "WAIFW") +
  scale_linetype_manual(values = c("dotted", "solid", "longdash"), name = "post-decline immunization", labels = c("0%", "20%", "40%")) +
  scale_x_continuous(name = "change in immunity", labels = scales::percent) +
  scale_y_continuous(name = "% difference in honeymoon time\n(modified vs. equal immune distribution)", labels = scales::percent) +
  theme_bw(base_size = 7) + 
  theme(legend.position = "bottom", 
        panel.grid.minor = element_blank(),
        strip.background = element_blank())
plot_grid(p1, p2, p3, ncol = 1, rel_heights = c(0.3, 0.25, 0.3), 
          labels = c("A", "B", "C", "D"), label_size = 8)
ggsave("figures/honeymoontime_sens_init_s_dist.pdf", width = 7, height = 6.5)
  

# load original beta hat
betahat_initI_sensitivity_overtime_flat = readRDS("data/output-data/betahat_initI_sensitivity_overtime.rds") %>%
  rename(beta_hat_flat = beta_hat) %>%
  select(-row_id)

p4 = betahat_initI_sensitivity_overtime %>% 
  filter(init_i_age != 2) %>%
  left_join(betahat_initI_sensitivity_overtime_flat) %>%
  mutate(waifw_id = factor(waifw_id, levels = c(1, 5, 4, 2, 3)), 
         abs_diff = beta_hat - beta_hat_flat, 
         pct_diff = (beta_hat - beta_hat_flat)/beta_hat_flat, 
         direction = ifelse(shape == "tilt", direction, direction*-1),
         nickname = factor(nickname, levels = c("tilt", "childhood", "adolescent", "middle age", "older age"))) %>%
  ggplot(aes(x = import_time, y = pct_diff, color = as.factor(direction * s_change_tol), 
             linetype = as.factor(init_i_age))) + 
  geom_line(lwd = 0.5) + 
  facet_grid(rows = vars(waifw_id), cols = vars(nickname), switch = "y",
             labeller = labeller(waifw_id = waifw_labs)) + 
  guides(color = guide_legend(nrow = 1)) +
  scale_color_manual(values = RColorBrewer::brewer.pal(7,"Greys")[2:7], 
                     name = "change in immunity", 
                     labels = paste0(sort(c(-1*tst_s_change_tol[c(1,3,5)],tst_s_change_tol[c(1,3,5)]))*100, "%")) +
  scale_linetype_discrete(name = "", labels = paste("initial infected\nindividual of age", c(5,10))) +
  scale_x_continuous(expand = c(0,0), breaks = seq(0,10,2), 
                     labels = c(" 0", "2", "4", "6", "8", "10  "),
                     name = "time of importation\n(in years since immunization decline)") + 
  scale_y_continuous(name = expression(paste("% difference in ", hat(beta)(t)/beta), "(modified vs. equal immune distribution)"),
                     labels = scales::percent) +
  theme_bw(base_size = 7) + 
  theme(legend.position = "bottom", 
        panel.grid.minor = element_blank(),
        strip.background = element_blank(), 
        strip.placement = "outside",
  )
ggsave("figures/betahat_sens_init_s_dist.pdf", p4, width = 7, height = 6.5)

# see the cases in which betahat/beta changes sign
betahat_initI_sensitivity_overtime %>% 
  left_join(betahat_initI_sensitivity_overtime_flat) %>%
  mutate(waifw_id = factor(waifw_id, levels = c(1, 5, 4, 2, 3)), 
         abs_diff = beta_hat - beta_hat_flat, 
         pct_diff = (beta_hat - beta_hat_flat)/beta_hat_flat, 
         direction = ifelse(shape == "tilt", direction, direction*-1),
         nickname = factor(nickname, levels = c("tilt", "childhood", "adolescent", "middle age", "older age"))) %>%
  mutate(diff_qual = sign(beta_hat/paras["beta0"]-1)*sign(beta_hat_flat/paras["beta0"]-1)<0) %>% 
  summarize(pct_diff_qual = sum(diff_qual)/n(), .by = c("shape"))
