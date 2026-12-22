#### R Code to
# 1) perform goodness of fit on adult encounter histories
# 2) estimate annual sex-specific guillemot survival using trap-dependent model
# 3) estimate inclusion probability of covariates
# 4) estimate impacts of covariates on sex-specific guillemot survival
# 5) analyse sex differences in guillemot attendance patterns.

#### packages ####
library(R2ucare)
library(IPMbook)
library(car)
library(tidyverse)
library(jagsUI)
library(MCMCvis)
library(corrplot)
library(bayestestR)
library(cowplot)
library(brms)
library(coda)

#### data & prep ####
# read in data and create encounter histories
adults <- read.csv("data/GU_1985_2026.csv")

# remove birds with unknown sex
sexed <- adults %>% filter(!sex == "")

# change sex to 0 for females and 1 for males
sexed$sex[sexed$sex=="F"] <- 1
sexed$sex[sexed$sex=="M"] <- 2

# create sex covariate for use in CJS models
sex <- sexed$sex
sex <- as.numeric(sex)

# create encounter histories
y <- sexed %>%
  select(X1985:X2026) %>%
  as.matrix()

#### perform GOF ####

# number of birds with a particular recapture history
size <- rep(1, nrow(y))

# overall gof test for CJS data
overall_CJS(y, size, rounding = 3) # very significant

# test for transience
test3sr(y, size)                   # fine
test3sm(y, size)

# test for trap-dependence
test2ct(y, size)                   # very significant
test2cl(y, size)

# split by sex
mch <- sexed %>% filter(sex == 2)
fch <- sexed %>% filter(sex == 1)

# create sex-specific encounter history
ym <- mch %>%
  select(X1985:X2026) %>%
  as.matrix()

yf <- fch %>%
  select(X1985:X2026) %>%
  as.matrix()

# number of birds with a particular recapture history
sizem <- rep(1, nrow(ym))
sizef <- rep(1, nrow(yf))

# males
overall_male <- overall_CJS(ym, sizem, rounding = 3) # very significant

# test for transience
test3sr(ym, sizem)                 
test3sm(ym, sizem)

# test for trap-dependence
twoct_male <- test2ct(ym, sizem)                   
test2cl(ym, sizem)

# females
overall_female <- overall_CJS(yf, sizef, rounding = 3) # very significant

# test for transience
test3sr(yf, sizef)                 
test3sm(yf, sizef)

# test for trap-dependence
twoct_female <- test2ct(yf, sizef)                   
test2cl(yf, sizef)

# trap dependence in overall data, males and females
# no transience present

# assess fit of model accounting for trap-dependence
# male
stat_male <- overall_male$chi2 - twoct_male$test2ct["stat"] # 72.279
df_male <- overall_male$degree_of_freedom - twoct_male$test2ct["df"] # 71
pvalue_male <- 1 - pchisq(stat_male, df_male) # 0.435

# female
stat_female <- overall_female$chi2 - twoct_female$test2ct["stat"] # 64.689
df_female <- overall_female$degree_of_freedom - twoct_female$test2ct["df"] # 80
pvalue_female <- 1 - pchisq(stat_female, df_female) # 0.893

#### time-dependent, trap-dependent model in Jags ####

# get first capture occasion
first <- apply(y, 1, function(x) min(which(x !=0)))

# write jags model file
cat(file = "cjs_tsm.txt", "
model {

  for(t in 1:(nyears-1)) { 
    
    ## priors
    phi[1,t] ~ dunif(0,1)
    phi[2,t] ~ dunif(0,1)
    p[t] ~ dunif(0,1)
    pprime[1,t] ~ dunif(0,1)
    pprime[2,t] ~ dunif(0,1)
     
    ## CJS model
     
    # survival and detection
    for (i in 1:nind) {
    
      gamma[1,i,t,1] <- phi[sex[i],t] * pprime[sex[i],t]
      gamma[1,i,t,2] <- phi[sex[i],t] * (1 - pprime[sex[i],t])
      gamma[1,i,t,3] <- 1 - phi[sex[i],t]
     
      gamma[2,i,t,1] <- phi[sex[i],t] * p[t]
      gamma[2,i,t,2] <- phi[sex[i],t] * (1 - p[t])
      gamma[2,i,t,3] <- 1 - phi[sex[i],t]
     
      gamma[3,i,t,1] <- 0
      gamma[3,i,t,2] <- 0
      gamma[3,i,t,3] <- 1
    } # i
     
    # observation
    omega[1,t,1] <- 1
    omega[1,t,2] <- 0
    omega[2,t,1] <- 0
    omega[2,t,2] <- 1
    omega[3,t,1] <- 0
    omega[3,t,2] <- 1
     
  }
   
  # likelihood
  for (i in 1:nind) {
    # latent state at first capture - is known
    z[i, f[i]] <- y[i, f[i]]
    for (t in (f[i]+1):nyears){
      # draw z(t) given z(t-1)
      z[i,t] ~ dcat(gamma[z[i,t-1], i, t-1,])
      # draw y(t) given z(t)
      y[i,t] ~ dcat(omega[z[i,t], t-1,])
    } # t
  } #i
 
}    
")

# create initial values
y[y == 0] <- 2

z <- y

for (i in 1:nrow(z)) z[i,1:first[i]] <- NA

z[z==0] <- 2

# define initial values
inits <- function() list(z = z)
inits()

# bundle jags data
jags.data <- list(y=y, f=first, nind=nrow(y), nyears = ncol(y), sex = sex)
str(jags.data)

# parameters monitored
parameters <- c("phi", "p", "pprime")

# MCMC details
n.iter <- 30000
n.burnin <- 10000
n.chains <- 4
n.thin <- 5

# run CJS model
cjs_trap <- jags(jags.data, inits, parameters, "cjs_tsm.txt", n.iter = n.iter, n.burnin = n.burnin, 
                  n.chains = n.chains, n.thin = n.thin,parallel = T)
print(cjs_trap)

MCMCsummary(cjs_trap, params = "phi", round = 3)
MCMCplot(cjs_trap, params = "phi", horiz = F)

MCMCsummary(cjs_trap, params = "p", round = 3)
MCMCplot(cjs_trap, params = "p", horiz = F)

MCMCsummary(cjs_trap, params = "pprime", round = 3)
MCMCplot(cjs_trap, params = "pprime", horiz = F)

traceplot(cjs_trap) # check results

#save(cjs_trap, file = "cjs_time_trap_sex_1985_2026_jags.RData")
#load("cjs_time_trap_sex_1985_2026_jags.RData")

#### plot time and sex dependent phi & p ####

# create dataframe of annual survival estimates
df <- as.data.frame(MCMCsummary(cjs_trap, params = "phi", round = 3))
df$sex <- rep(c("F", "M"), 41)
df$year <- rep(1986:2026, each = 2)

# plot annual survival
df$lci <- df$mean - df$`2.5%`
df$uci <- df$`97.5%`-df$mean

mean(df$mean[df$sex=="F"]) # 0.936
mean(df$mean[df$sex=="M"]) # 0.934

# highlight HPAI year with different point
(phi.t.s <- ggplot(df, aes(x = year, y = mean, colour = sex)) +
    geom_point(aes(shape = interaction(sex, year == 2024)), position = position_dodge(0.7)) +
    scale_shape_manual(values = c("F.FALSE" = 16, "F.TRUE" = 1, "M.FALSE" = 17, "M.TRUE" = 2)) +
    geom_errorbar(aes(ymin = mean - lci, ymax = mean + uci), position = position_dodge(0.7), width = 0.5) +
    scale_color_manual(values = c("#1B9E77FF", "#7570B3FF")) +
    geom_hline(yintercept=0.936, col = "#7570B3FF", lty = 2) +
    geom_hline(yintercept=0.934, col = "#1B9E77FF") +
    theme_classic() + 
    xlab("") + ylab("Apparent survival") +
    scale_x_continuous(breaks=c(1985, 1990, 1995, 2000, 2005, 2010, 2015, 2020, 2025), expand=c(0.01)) +
    scale_y_continuous(breaks=c(0.5, 0.6, 0.7, 0.8, 0.9, 1), limits = c(0.5, 1.00)) +
    theme(legend.position = "none", 
          legend.position.inside = c(0.06, 0.16), 
          axis.text = element_text(size = 8), 
          axis.title = element_text(size = 10), 
          legend.text = element_text(size = 6), 
          legend.title = element_text(size = 6), 
          legend.key.size = unit(0.3, 'cm')))

# add bar plot of annual bias in survival 
male <- df %>% filter(sex == "M")
female <- df %>% filter(sex == 'F')

# estimate annual difference between male and female as a percentage
sex_diff <- as.data.frame(((male$mean-female$mean)/female$mean)*100)
colnames(sex_diff) <- "diff"
sex_diff$year <- seq(1986, 2026, 1)

(bar <- ggplot(sex_diff, aes(x = year, y = diff)) +
    geom_bar(stat = "identity") +
    theme_classic() + 
    ylab(expression(paste(Delta, phi, "(%)"))) +
    scale_x_continuous(breaks=c(1985, 1990, 1995, 2000, 2005, 2010, 2015, 2020, 2025), expand=c(0.01)) +
    theme(axis.line.x = element_blank(), 
          axis.title.x = element_blank(), 
          axis.text.x = element_blank(), 
          axis.ticks.x = element_blank(), 
          axis.text.y = element_text(size = 7), 
          axis.title.y = element_text(size = 8)))

(comb_phi <- plot_grid(bar, phi.t.s, ncol = 1, rel_heights = c(0.3, 1), align = "v", 
                   labels = c("A"), label_size = 10))

(comb2 <- ggdraw() +
    draw_plot(comb_phi) +
    theme(panel.background = element_rect(fill = "white")) +
    panel_border(colour = "white"))

save_plot("phi_bar_2026.pdf", comb2, base_height = 3.5, base_width = 6.5, dpi = 600)
save_plot("phi_bar_2026.png", comb2, base_height = 3.5, base_width = 6.5, dpi = 600)

# create dataframe of annual p estimates
df1 <- as.data.frame(MCMCsummary(cjs_trap, params = "p", round = 3))
df1$year <- seq(1986, 2026, 1)

# plot
df1$lci <- df1$mean - df1$`2.5%`
df1$uci <- df1$`97.5%`-df1$mean

mean(df1$mean) # 0.405

(p.t.s <- ggplot(df1, aes(x = year, y = mean)) +
    geom_point(col = "grey30") +
    geom_errorbar(aes(ymin = mean - lci, ymax = mean + uci), col = "grey30", width = 0.5) +
    geom_hline(yintercept=0.405, col = "grey30", lty = 2) +
    theme_classic() + 
    xlab("Year") + ylab("Encounter probability p") +
    scale_x_continuous(breaks=c(1985, 1990, 1995, 2000, 2005, 2010, 2015, 2020, 2025), expand=c(0.01)) +
    scale_y_continuous(breaks=c(0, 0.2, 0.4, 0.6, 0.8, 1.00)) +
    theme(legend.position = "inside", 
          legend.position.inside = c(0.85, 0.95), 
          axis.text = element_text(size = 8), 
          axis.title = element_text(size = 10), 
          legend.text = element_text(size = 6), 
          legend.title = element_text(size = 6), 
          legend.key.size = unit(0.3, 'cm')))

(fixed_p <- ggdraw() +
    draw_plot(p.t.s) +
    theme(panel.background = element_rect(fill = "white")) +
    panel_border(colour = "white"))

#save_plot("p_t_cjs_jags.pdf", fixed_p, base_height = 3, base_width = 6.5, dpi = 600)
#save_plot("p_t_cjs_jags.png", fixed_p, base_height = 3, base_width = 6.5, dpi = 600)

# create dataframe of annual pprime estimates
df2 <- as.data.frame(MCMCsummary(cjs_trap, params = "pprime", round = 3))
df2$sex <- rep(c("F", "M"), 41)
df2$year <- rep(1986:2026, each = 2)

# plot annual survival
df2$lci <- df2$mean - df2$`2.5%`
df2$uci <- df2$`97.5%`-df2$mean

mean(df2$mean[df2$sex=="F"]) # 0.880
mean(df2$mean[df2$sex=="M"]) # 0.916

# highlight HPAI by different point
(pprime.t.s <- ggplot(df2, aes(x = year, y = mean, colour = sex)) +
    geom_point(aes(shape = interaction(sex, year == 2024)), position = position_dodge(0.7)) +
    scale_shape_manual(values = c("F.FALSE" = 16, "F.TRUE" = 1, "M.FALSE" = 17, "M.TRUE" = 2), guide = "none") +
    geom_errorbar(aes(ymin = mean - lci, ymax = mean + uci), position = position_dodge(0.7), width = 0.5) +
    scale_color_manual(values = c("#1B9E77FF", "#7570B3FF"), name = "Sex") +
    geom_hline(yintercept=0.916, col = "#7570B3FF", lty = 2) +
    geom_hline(yintercept=0.880, col = "#1B9E77FF") +
    theme_classic() + 
    xlab("Year") + ylab("Encounter probability p'") +
    scale_x_continuous(breaks=c(1985, 1990, 1995, 2000, 2005, 2010, 2015, 2020, 2025), expand=c(0.01)) +
    guides(colour = guide_legend(override.aes=list(shape=c(16,17)))) +
    theme(legend.position = "inside", 
          legend.position.inside = c(0.06, 0.16), 
          axis.text = element_text(size = 8), 
          axis.title = element_text(size = 10), 
          legend.text = element_text(size = 6), 
          legend.title = element_text(size = 6), 
          legend.key.size = unit(0.3, 'cm')))

# add bar plot of annual bias in encounter probability 
male_p <- df2 %>% filter(sex == "M")
female_p <- df2 %>% filter(sex == 'F')

# estimate annual difference between male and female as a percentage
sex_diff_p <- as.data.frame(((male_p$mean-female_p$mean)/female_p$mean)*100)
colnames(sex_diff_p) <- "diff"
sex_diff_p$year <- seq(1986, 2026, 1)

(bar_p <- ggplot(sex_diff_p, aes(x = year, y = diff)) +
    geom_bar(stat = "identity") +
    theme_classic() + 
    ylab(expression(paste(Delta, "p' (%)"))) +
    scale_x_continuous(breaks=c(1985, 1990, 1995, 2000, 2005, 2010, 2015, 2020, 2025), expand=c(0.01)) +
    theme(axis.line.x = element_blank(), 
          axis.title.x = element_blank(), 
          axis.text.x = element_blank(), 
          axis.ticks.x = element_blank(), 
          axis.text.y = element_text(size = 7), 
          axis.title.y = element_text(size = 8)))

### phi and p together 

(comb_pprime <- plot_grid(bar_p, pprime.t.s, ncol = 1, rel_heights = c(0.3, 1), align = "v", 
                   labels = c("B"), label_size = 10))

(phi_pprime_plot <- plot_grid(comb_phi, comb_pprime, ncol = 1))

(phi_pprime_plot_final <- ggdraw() +
    draw_plot(phi_pprime_plot) +
    theme(panel.background = element_rect(fill = "white")) +
    panel_border(colour = "white"))

save_plot("bar_phi_p_2026_v2.pdf", phi_pprime_plot_final, base_height = 6, base_width = 6.5, dpi = 600)
save_plot("bar_phi_p_2026_v2.png", phi_pprime_plot_final, base_height = 6, base_width = 6.5, dpi = 600)

#### test inclusion probability of covariates ####

# import covariates
cov <- read.csv("data/model_covariates.csv")
round(cor(cov), 3)
corrplot(cor(cov))

# correlations between wind and wave covariates and sst covariates, but not between 
# ssts and storminess

# standardise (z-score)
cov2 <- cov %>% mutate_at(c("wind30", "wind35", "waves7", "waves10", "prelay_sst", "brood_sst", "postfledge_sst", "pop"), 
                          ~ (scale(.) %>% as.vector))

# calculate variance inflation factor
cov2$dummy <- rnorm(nrow(cov2))
vif(lm(dummy ~ wind30 + wind35 + waves7 + waves10 + prelay_sst + brood_sst + postfledge_sst + pop, data = cov2))
vif(lm(dummy ~ wind35 + prelay_sst + brood_sst + postfledge_sst + pop, data = cov2))
# VIF ok when only one wind and wave covariate (ok with both waves but dont need both)(even need one?)

cov2$female <- df$mean[df$sex == "F"]
cov2$male <- df$mean[df$sex == "M"]

# write jags model file
cat(file = "ssm_cov1.txt", "
model {
  # ---------------------------------------------------
  # estimate covariate impacts on sex-specific survival
  # F = 1
  # M = 2
  # ---------------------------------------------------
  
  # intercepts 
  alpha[1] ~ dnorm(0, 0.001)
  alpha[2] ~ dnorm(0, 0.001)
  
  delta ~ dbeta(1,1) # prior distribution for the number of included variables (let model estimate)
  
  for (j in 1:J) { # for every covariate (column)
    gamma1[j] ~ dbern(delta) # estimate inclusion probability
    gamma2[j] ~ dbern(delta)
    
    beta1T[j] ~ dnorm(0, 0.001) # prior for slope
    beta2T[j] ~ dnorm(0, 0.001)
    beta1[j] <- gamma1[j] * beta1T[j]
    beta2[j] <- gamma2[j] * beta2T[j]
  }
  
  for(t in 1:(nyears-1)) { 
    
    ## priors and linear models
    
    logit(phi[1,t]) <- alpha[1] + inprod(X[t,], beta1)
    logit(phi[2,t]) <- alpha[2] + inprod(X[t,], beta2)
    
    p[t] ~ dunif(0,1)
    pprime[1,t] ~ dunif(0,1)
    pprime[2,t] ~ dunif(0,1)
     
    ## CJS model
     
    # survival and detection
    for (i in 1:nind) {
    
      gamma[1,i,t,1] <- phi[sex[i],t] * pprime[sex[i],t]
      gamma[1,i,t,2] <- phi[sex[i],t] * (1 - pprime[sex[i],t])
      gamma[1,i,t,3] <- 1 - phi[sex[i],t]
     
      gamma[2,i,t,1] <- phi[sex[i],t] * p[t]
      gamma[2,i,t,2] <- phi[sex[i],t] * (1 - p[t])
      gamma[2,i,t,3] <- 1 - phi[sex[i],t]
     
      gamma[3,i,t,1] <- 0
      gamma[3,i,t,2] <- 0
      gamma[3,i,t,3] <- 1
    } # i
     
    # observation
    omega[1,t,1] <- 1
    omega[1,t,2] <- 0
    omega[2,t,1] <- 0
    omega[2,t,2] <- 1
    omega[3,t,1] <- 0
    omega[3,t,2] <- 1
     
  } # t
   
  # likelihood
  for (i in 1:nind) {
    # latent state at first capture - is known
    z[i, f[i]] <- y[i, f[i]]
    for (t in (f[i]+1):nyears){
      # draw z(t) given z(t-1)
      z[i,t] ~ dcat(gamma[z[i,t-1], i, t-1,])
      # draw y(t) given z(t)
      y[i,t] ~ dcat(omega[z[i,t], t-1,])
    } # t
  } #i
  
}    
")

# covariates
X <- cov2
X <- X %>% select(3, 6:9)
X <- as.matrix(X)

# bundle jags data
jags.data <- list(y=y, f=first, nind=nrow(y), nyears = ncol(y), sex = sex, X = X, J = ncol(X))
str(jags.data)

# parameters monitored
parameters <- c("alpha", "beta1", "beta2", "sigma.beta", "phi", "p", "pprime", "gamma1", "gamma2", "delta")

# MCMC details
n.iter <- 80000
n.burnin <- 40000
n.chains <- 4
n.thin <- 10

# run CJS model
ssm_inclusion <- jags(jags.data, inits, parameters, "ssm_cov1.txt", n.iter = n.iter, n.burnin = n.burnin, 
                      n.chains = n.chains, n.thin = n.thin,parallel = T)
print(ssm_inclusion)

MCMCsummary(ssm_inclusion, params = c("gamma1", "gamma2"), round = 3)
MCMCtrace(ssm_inclusion, params = c("gamma1", "gamma2"), pdf = F, ind = T)

# save inclusion probability model
#save(ssm_inclusion, file = "cjs_inclusion_2026.RData")
#load("cjs_inclusion_2026.RData")

# inclusion probability models select 35m/s wind for females and brood SST for males
# so use these as covariates in models

#### CJS model with selected covariates ####

cat(file = "ssm_cov_mf.txt", "
model {
  # ---------------------------------------------------
  # estimate covariate impacts on sex-specific survival
  # F = 1
  # M = 2
  # ---------------------------------------------------
  
  # intercepts 
  alpha[1] ~ dnorm(0, 0.001)
  alpha[2] ~ dnorm(0, 0.001)
  
  # slopes
  beta[1] ~ dnorm(0, 0.001)
  beta[2] ~ dnorm(0, 0.001)
  
  # random effects
  sigma.epsf ~ dunif(0,10)
  tau.epsf <- pow(sigma.epsf, -2)
  sigma.epsm ~ dunif(0,10)
  tau.epsm <- pow(sigma.epsm, -2)
  
  for(t in 1:(nyears-1)) { 
    
    ## priors and linear models
    
    logit(phi[1,t]) <- alpha[1] + beta[1] * covf[t] + epsf[t]
    logit(phi[2,t]) <- alpha[2] + beta[2] * covm[t] + epsm[t]
    
    epsf[t] ~ dnorm(0, tau.epsf)
    epsm[t] ~ dnorm(0, tau.epsm)
    
    p[t] ~ dunif(0,1)
    pprime[1,t] ~ dunif(0,1)
    pprime[2,t] ~ dunif(0,1)
     
    ## CJS model
     
    # survival and detection
    for (i in 1:nind) {
    
      gamma[1,i,t,1] <- phi[sex[i],t] * pprime[sex[i],t]
      gamma[1,i,t,2] <- phi[sex[i],t] * (1 - pprime[sex[i],t])
      gamma[1,i,t,3] <- 1 - phi[sex[i],t]
     
      gamma[2,i,t,1] <- phi[sex[i],t] * p[t]
      gamma[2,i,t,2] <- phi[sex[i],t] * (1 - p[t])
      gamma[2,i,t,3] <- 1 - phi[sex[i],t]
     
      gamma[3,i,t,1] <- 0
      gamma[3,i,t,2] <- 0
      gamma[3,i,t,3] <- 1
    } # i
     
    # observation
    omega[1,t,1] <- 1
    omega[1,t,2] <- 0
    omega[2,t,1] <- 0
    omega[2,t,2] <- 1
    omega[3,t,1] <- 0
    omega[3,t,2] <- 1
     
  } # t
   
  # likelihood
  for (i in 1:nind) {
    # latent state at first capture - is known
    z[i, f[i]] <- y[i, f[i]]
    for (t in (f[i]+1):nyears){
      # draw z(t) given z(t-1)
      z[i,t] ~ dcat(gamma[z[i,t-1], i, t-1,])
      # draw y(t) given z(t)
      y[i,t] ~ dcat(omega[z[i,t], t-1,])
    } # t
  } #i
  
}    
")

# create initial values
y[y == 0] <- 2

z <- y

for (i in 1:nrow(z)) z[i,1:first[i]] <- NA

z[z==0] <- 2

# define initial values
inits <- function() list(z = z)
inits()

# bundle jags data
jags.data <- list(y=y, f=first, nind=nrow(y), nyears = ncol(y), sex = sex, covf = cov2$wind35, 
                  covm = cov2$brood_sst)
str(jags.data)

# parameters monitored
parameters <- c("alpha", "beta", "phi", "p", "pprime", "sigma.epsf", "sigma.epsm")

# MCMC details
n.iter <- 80000
n.burnin <- 40000
n.chains <- 4
n.thin <- 10

# run CJS model
ssm_sex_cov <- jags(jags.data, inits, parameters, "ssm_cov_mf.txt", n.iter = n.iter, n.burnin = n.burnin, 
                             n.chains = n.chains, n.thin = n.thin,parallel = T)

options(max.print = 99999) # prints entire model output - need f of sigma.eps (pd)
print(ssm_sex_cov)

#save(ssm_sex_cov, file = "cjs_mf_cov_2026.RData")
#load("cjs_mf_cov_2026.RData")

MCMCsummary(ssm_sex_cov, params = c("alpha", "beta", "sigma.epsf", "sigma.epsm"))
MCMCplot(ssm_sex_cov, params = c("alpha", "beta", "sigma.epsf", "sigma.epsm"))
MCMCtrace(ssm_sex_cov, params = c("alpha", "beta", "sigma.epsf", "sigma.epsm"), pdf = F, ind = T)

#### plot covariate effects ####
male$brood_sst <- cov$brood_sst
female$wind <- cov$wind35

# estimate female storm effect
alphaf <- ssm_sex_cov$sims.list$alpha[,1]
betaf <- ssm_sex_cov$sims.list$beta[,1]

# predict survival for each iteration
predicted_survival_f <- matrix(NA, 
                               nrow = length(alphaf), 
                               ncol = length(cov2$wind35))
for (i in 1:length(alphaf)){
  for (j in 1:length(cov2$wind35)){
    predicted_survival_f[i,j] <- plogis(alphaf[i] + 
                                          betaf[i] * cov2$wind35[j])
  }
}

# calculate posterior mean and CI
mean_survival_f <- apply(predicted_survival_f, 2, mean)
lci_f <- apply(predicted_survival_f, 2, quantile, prob = 2.5/100)
uci_f <- apply(predicted_survival_f, 2, quantile, prob = 97.5/100)
ord_f <- order(cov2$wind35)
df_f <- data.frame(wind35 = cov2$wind35[ord_f],
                   survival = mean_survival_f[ord_f],
                   lci = lci_f[ord_f],
                   uci = uci_f[ord_f],
                   wind35_n = cov$wind35[ord_f])

# ggplot
(wind35_plot <- df_f %>%
    ggplot() + 
    geom_point(data = female, aes(x = wind, y = mean), col = "gray70", size = 1) +
    aes(x = wind35_n, y = survival) + 
    geom_line(col = "#1B9E77FF") + 
    geom_ribbon(aes(ymin = lci, ymax = uci), fill = "#1B9E77FF", alpha = 0.4) + 
    ylim(0.69,1) + 
    scale_x_continuous(breaks = c(3, 6, 9, 12, 15, 18)) +
    labs(x = "Days > 35 m/s wind", y = "Female survival") +
    theme_bw() + 
    theme(axis.text.x = element_text(size = 6, colour = "black"), 
          axis.text.y = element_text(size = 6, colour = "black"), 
          axis.title = element_text(size = 8), 
          axis.ticks = element_line(size = 0.1), 
          panel.grid = element_line(size = 0.2))) 

# plot male sst effect
alpham <- ssm_sex_cov$sims.list$alpha[,2]
betam <- ssm_sex_cov$sims.list$beta[,2]

# predict survival for each iteration
predicted_survival_m <- matrix(NA, 
                               nrow = length(alpham), 
                               ncol = length(cov2$brood_sst))
for (i in 1:length(alpham)){
  for (j in 1:length(cov2$brood_sst)){
    predicted_survival_m[i,j] <- plogis(alpham[i] + 
                                          betam[i] * cov2$brood_sst[j])
  }
}

# calculate posterior mean and CI
mean_survival_m <- apply(predicted_survival_m, 2, mean)
lci_m <- apply(predicted_survival_m, 2, quantile, prob = 2.5/100)
uci_m <- apply(predicted_survival_m, 2, quantile, prob = 97.5/100)
ord_m <- order(cov2$brood_sst)
df_m <- data.frame(brood_sst = cov2$brood_sst[ord_m],
                   survival = mean_survival_m[ord_m],
                   lci = lci_m[ord_m],
                   uci = uci_m[ord_m],
                   brood_sst_n = cov$brood_sst[ord_m])

# ggplot
(brood_sst_plot <- df_m %>%
    ggplot() + 
    geom_point(data = male, aes(x = brood_sst, y = mean), col = "gray70", size = 1) +
    aes(x = brood_sst_n, y = survival) + 
    geom_line(col = "#7570B3FF") + 
    geom_ribbon(aes(ymin = lci, ymax = uci), fill = "#7570B3FF", alpha = 0.4) + 
    ylim(0.69,1) + 
    labs(x = "Chick-rearing SST ºC", y = "Male survival") +
    theme_bw() + 
    theme(axis.text.x = element_text(size = 6, colour = "black"), 
          axis.text.y = element_text(size = 6, colour = "black"), 
          axis.title = element_text(size = 8), 
          axis.ticks = element_line(size = 0.1), 
          panel.grid = element_line(size = 0.2))) 

(both <- plot_grid(wind35_plot, brood_sst_plot, labels = c("A", "B"), label_size = 8))

(both_final <- ggdraw() +
    draw_plot(both) +
    theme(panel.background = element_rect(fill = "white")) +
    panel_border(colour = "white"))

save_plot("mf_cov_results.pdf", both_final, base_height = 3, base_width = 7, dpi = 600)
save_plot("mf_cov_results.png", both_final, base_height = 3, base_width = 7, dpi = 600)

#### analyse daily attendance patterns ####

# read in attendance data
attendance <- read.csv("data/attendance_data.csv")

# model - how does presence vary during the day among sexes and breeding periods
# include a site as a random effect to account for repeated observations from the 
# same sites.

priors <- c(prior(normal(0,2), class = "b"), 
            prior(normal(0, 5), class = "Intercept"), 
            prior(exponential(1), class = "sd"))

bmm <- brm(
  present ~ hour * sex * period + (1|site),
  family = bernoulli(link = "logit"),
  data = attendance,
  chains = 4,
  iter = 6000,
  prior = priors,
  cores = 3
)

summary(bmm)

#save(bmm, file = "brms_mixed_model_site.RData")
#load("brms_mixed_model_site.RData")

# plot model results
attendance$hour <- as.numeric(attendance$hour)
attendance$sex <- as.factor(attendance$sex)
attendance$period <- as.factor(attendance$period)

# Prediction dataset
pred_grid <- expand.grid(hour = seq(min(attendance$hour), max(attendance$hour),length.out = 100),
                         sex = levels(attendance$sex), period = levels(attendance$period))

pred <- posterior_epred(bmm, newdata = pred_grid, re_formula = NA)

pred_df <- pred_grid %>% mutate(estimate = apply(pred, 2, mean), lower = apply(pred, 2, quantile, 0.025), 
                                upper = apply(pred, 2, quantile, 0.975))

# change order of factor levels to occur in order of breeding season
pred_df$period <- factor(pred_df$period,levels = c("pre-laying", "incubation", "brooding"))

# change brooding to chick-rearing
levels(pred_df$period)[levels(pred_df$period) == "brooding"] <- "chick-rearing"

(p1 <- ggplot(pred_df, aes(x = hour, y = estimate, colour = sex, fill = sex, linetype = sex)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, colour = NA) +
    geom_line() +
    facet_wrap(~period, nrow = 1) +
    scale_y_continuous(limits = c(0, 1), name = "Probability of presence") +
    scale_x_continuous(name = "Hour of day", breaks = c(5, 10, 15, 20), 
                       labels = c("05:00", "10:00", "15:00", "20:00")) +
    scale_colour_manual(values = c("f" = "#1B9E77FF", "m" = "#7570B3FF"), labels = c("female", "male")) +
    scale_fill_manual(values = c("f" = "#1B9E77FF", "m" = "#7570B3FF"), labels = c("female", "male")) +
    scale_linetype_manual(values = c("f" = "solid", "m" = "dashed"), labels = c("female", "male")) +
    theme_bw() +
    theme(strip.background = element_blank(),
          legend.position = "inside", 
          legend.text = element_text(size = 8), 
          legend.title = element_text(size = 8), 
          legend.key.size = unit(0.4, 'cm'),
          legend.position.inside = c(0.93, 0.2),
          legend.background = element_blank(),
          axis.text = element_text(size = 8), 
          axis.title = element_text(size = 10)))

(p1_final <- ggdraw() +
    draw_plot(p1) +
    theme(panel.background = element_rect(fill = "white")) +
    panel_border(colour = "white"))

save_plot("daily_attendance_2.pdf", p1_final, base_height = 2.7, base_width = 7, dpi = 600)
save_plot("daily_attendance_2.png", p1_final, base_height = 2.7, base_width = 7, dpi = 600)
