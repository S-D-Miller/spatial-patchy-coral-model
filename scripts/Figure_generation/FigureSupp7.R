rm(list=ls())

##############
##############
#Loads in necessary packages
##############
##############
library(tidyverse)
source("scripts\\model_functions.R")

##############
##############
#Loads in data
##############
##############
hysteresis_outputs <- read.csv("data\\nocluster_outputs_default_params.csv")
hysteresis_outputs$unique_id_rep <- paste(hysteresis_outputs$prop_cluster, hysteresis_outputs$prop_structure, hysteresis_outputs$rep, sep = "_")
hysteresis_outputs_cluster <- read.csv("data\\cluster_outputs_default_params.csv")
hysteresis_outputs_cluster$unique_id_rep <- paste(hysteresis_outputs_cluster$prop_cluster, hysteresis_outputs_cluster$prop_structure, hysteresis_outputs_cluster$rep, sep = "_")
hysteresis_outputs <- rbind(hysteresis_outputs, hysteresis_outputs_cluster)

#Uniform landscape
uniform_hysteresis <- read.csv("data\\uniform_outputs_default_params.csv")

#Plot locations for all data points
plot_locs <- data.frame("quadrant" = c("0", "1", "2", "3", "4"),
                        "plot_loc" = c(1, 2, 3, 4, 5))

##############
##############
#CALCULATE BISTABLE REGIONS
##############
##############
#Default values
#First  calculate equilibrium values so we  can scale the bistability magnitude
equilibrium_characteristics_spatial <- hysteresis_outputs %>%
  group_by(unique_id_rep) %>%
  reframe(p_struc = mean(p_struc),
          clump = mean(clump),
          high_C = mean(high_C_init_high_C),
          low_C = mean(low_C_init_low_C),
          high_M = mean(high_M_init_low_C),
          low_M = mean(low_M_init_high_C))
#Do the same for the uniform values
uniform_characteristics <- uniform_hysteresis %>%
  group_by(unique_id_rep) %>%
  reframe(p_struc = mean(p_struc),
          clump = mean(clump),
          high_C = mean(high_C_init_high_C),
          low_C = mean(low_C_init_low_C),
          high_M = mean(high_M_init_low_C),
          low_M = mean(low_M_init_high_C))

equilibrium_characteristics <- rbind(equilibrium_characteristics_spatial, uniform_characteristics)

#Now we calculate the bistable region of the uniform landscape
bistable_uniform <- calculate_bistable_region(uniform_hysteresis, unique(uniform_hysteresis$unique_id_rep))[[1]] %>%
  mutate(quadrant = 0)
#...and now for the the first landscape
bistable_dat <- calculate_bistable_region(hysteresis_outputs, unique(hysteresis_outputs$unique_id_rep)[1])[[1]]
#Then loop over all other landscapes
for(i in 2:length(unique(hysteresis_outputs$unique_id_rep))){
  
  bistable_dat <- rbind(bistable_dat, 
                        calculate_bistable_region(hysteresis_outputs, unique(hysteresis_outputs$unique_id_rep)[i])[[1]])
  
}

#Creates a "quadrant" column that converts the amount of habitat into a category based on 0-25%, 25-50%, etc.
bistable_dat <- bistable_dat %>%
  mutate(quadrant = ifelse(p_struc <= 0.25, "4",
                           ifelse(p_struc > 0.25 & p_struc <= 0.50, "3",
                                  ifelse(p_struc > 0.5 & p_struc <= 0.75, "2", "1")))) %>%
  rbind(bistable_uniform) %>%
  inner_join(equilibrium_characteristics) %>%
  mutate(prop_possible = median_diff / (high_C - low_C)) %>%
  left_join(plot_locs, by = "quadrant")

#==================================================
#==================================================
#==================================================
#Example figs
#==================================================
#==================================================
#==================================================
coral_col <- "firebrick2"
macro_col <- "deepskyblue4"
dat <- hysteresis_outputs

min_diff <- bistable_dat %>%
  filter(bistable_range == max(bistable_dat$bistable_range))
max_diff <- bistable_dat %>%
  filter(median_diff == max(bistable_dat$median_diff))

#MLow difference: "0.5_0.3_3"
rep_id <- "0.2_0.3_8"

min_diff <- bistable_dat %>%
  filter(unique_id_rep == rep_id)

min_plot <- hysteresis_outputs %>%
  filter(unique_id_rep == rep_id)

#Filters out rep and C initially high
min_C <- dat %>%
  filter(unique_id_rep == rep_id) %>%
  filter(high_initial_var == "C") %>%
  arrange(dV)

#Filters out rep and M initially high
min_M <- dat %>%
  filter(unique_id_rep == rep_id) %>%
  filter(high_initial_var == "Mi") %>%
  arrange(dV)

dev.new()
plot(min_plot$dV[min_plot$high_initial_var == "C"],
     min_plot$end_C[min_plot$high_initial_var == "C"], type = 'l',
     xlim = c(0, 6), ylim = c(0, 0.55),
     ylab = "", xlab = "",
     col = coral_col, lwd = 3, cex.axis = 1.35)
points(min_plot$dV[min_plot$high_initial_var == "Mi"],
       min_plot$end_C[min_plot$high_initial_var == "Mi"], type = 'l',
       col = macro_col, lwd = 3, lty = 2)
#Points showing the C range
points(min_diff$bistable_min - 0.25, 
       min_plot$end_C[min_plot$dV == min_diff$bistable_min - 0.25 & min_plot$high_initial_var == "C"],
       cex = 2, col = "black", pch = 16)
points(min_diff$bistable_max + 0.25, 
       min_plot$end_C[min_plot$dV == min_diff$bistable_max + 0.25 & min_plot$high_initial_var == "C"],
       cex = 2, col = "black", pch = 16)

#Line showing range of bistable region
segments(min_diff$bistable_min, 0.53, min_diff$bistable_max, 0.53, lwd = 3, col = "black")
#Text showing bistable range
text(mean(c(min_diff$bistable_min, min_diff$bistable_max)), 0.548, labels = "Multistable range = 3.0", cex = 1.15)

#Lines showing bistable magnitude
segments(seq(min_diff$bistable_min, min_diff$bistable_max, by = 0.25), 
         min_C$end_C[min_C$dV %in% seq(min_diff$bistable_min, min_diff$bistable_max, by = 0.25)], 
         seq(min_diff$bistable_min, min_diff$bistable_max, by = 0.25), 
         min_M$end_C[min_M$dV %in% seq(min_diff$bistable_min, min_diff$bistable_max, by = 0.25)],
         lty = 1, lwd = 2, col = 'gray50')
#Text showing bistable range
text(1.1, 0.42, labels = "Magnitude = 0.21", cex = 1.15)
text(1.1, 0.4, labels = "(median of vertical bars)", cex = 1)


#Margin text
mtext("Equilibrium coral cover", 2, line = 2.5, cex = 1.75)
mtext(expression(paste("Herbivory (", d[V], ")")), 1, line = 3.1, cex = 1.75)

#Panel Label
text(0, 0.55, "a)", cex = 2)

#Legend
legend('right', col = c(coral_col, macro_col), legend = c("High C", "High M"),
       lty = c(1,2), lwd = 2.5, cex = 1)


#Max diff: 0.5_0.8_6
rep_id <- "0.5_0.8_6"

max_diff <- bistable_dat %>%
  filter(unique_id_rep == rep_id)

max_plot <- hysteresis_outputs %>%
  filter(unique_id_rep == rep_id)

#Filters out rep and C initially high
max_C <- dat %>%
  filter(unique_id_rep == rep_id) %>%
  filter(high_initial_var == "C") %>%
  arrange(dV)

#Filters out rep and M initially high
max_M <- dat %>%
  filter(unique_id_rep == rep_id) %>%
  filter(high_initial_var == "Mi") %>%
  arrange(dV)

dev.new()
plot(max_plot$dV[max_plot$high_initial_var == "C"],
     max_plot$end_C[max_plot$high_initial_var == "C"], type = 'l',
     xlim = c(0, 6), ylim = c(0, 0.55),
     ylab = "", xlab = "",
     col = coral_col, lwd = 3, cex.axis = 1.35)
points(max_plot$dV[max_plot$high_initial_var == "Mi"],
       max_plot$end_C[max_plot$high_initial_var == "Mi"], type = 'l',
       col = macro_col, lwd = 3, lty = 2)
#Points showing the C range
points(max_diff$bistable_min - 0.25, 
       max_plot$end_C[max_plot$dV == max_diff$bistable_min - 0.25 & max_plot$high_initial_var == "C"],
       cex = 2, col = "black", pch = 16)
points(max_diff$bistable_max + 0.25, 
       max_plot$end_C[max_plot$dV == max_diff$bistable_max + 0.25 & max_plot$high_initial_var == "C"],
       cex = 2, col = "black", pch = 16)

#Line showing range of bistable region
segments(max_diff$bistable_min, 0.53, max_diff$bistable_max, 0.53, lwd = 3, col = "black")
#Text showing bistable range
text(mean(c(max_diff$bistable_min, max_diff$bistable_max)), 0.548, labels = "Multistable range = 1.75", cex = 1.15)

#Lines showing bistable magnitude
segments(seq(max_diff$bistable_min, max_diff$bistable_max, by = 0.25), 
         max_C$end_C[max_C$dV %in% seq(max_diff$bistable_min, max_diff$bistable_max, by = 0.25)], 
         seq(max_diff$bistable_min, max_diff$bistable_max, by = 0.25), 
         max_M$end_C[max_M$dV %in% seq(max_diff$bistable_min, max_diff$bistable_max, by = 0.25)],
         lty = 1, lwd = 2, col = 'gray50')
#Text showing bistable range
text(1.45, 0.42, labels = "Magnitude = 0.48", cex = 1.15)
text(1.45, 0.4, labels = "(median of vertical bars)", cex = 1)


#Margin text
mtext("Equilibrium coral cover", 2, line = 2.5, cex = 1.75)
mtext(expression(paste("Herbivory (", d[V], ")")), 1, line = 3.1, cex = 1.75)

#Panel Label
text(0, 0.55, "b)", cex = 2)

#Legend
legend('right', col = c(coral_col, macro_col), legend = c("High C", "High M"),
       lty = c(1,2), lwd = 2.5, cex = 1)