rm(list=ls())

##############
##############
#Loads in necessary packages
##############
##############
library(tidyverse)
library(data.table)
source("scripts\\model_functions.R")

##############
##############
#Loads in data
##############
##############

########
#Landscape level
########
hysteresis_outputs <- read.csv("data\\nocluster_outputs_default_params.csv")
hysteresis_outputs$unique_id_rep <- paste(hysteresis_outputs$prop_cluster, hysteresis_outputs$prop_structure, hysteresis_outputs$rep, sep = "_")
hysteresis_outputs_cluster <- read.csv("data\\cluster_outputs_default_params.csv")
hysteresis_outputs_cluster$unique_id_rep <- paste(hysteresis_outputs_cluster$prop_cluster, hysteresis_outputs_cluster$prop_structure, hysteresis_outputs_cluster$rep, sep = "_")
hysteresis_outputs <- rbind(hysteresis_outputs, hysteresis_outputs_cluster)

#########
#Cell level
#########
#Gets the high coral equilibrium for each landscape
to_merge <- hysteresis_outputs %>%
  group_by(unique_id_rep) %>%
  reframe(high_C_init_high_C = first(high_C_init_high_C))

###Loads in data
dat_cells <- readRDS("data\\cell_outputs_cluster.rds")
dat_cells2 <- readRDS("data\\cell_outputs_nocluster.rds")

#Converts list to a dataframe
#First element
cell_outputs <- rbindlist(dat_cells[[1]]) %>%
  mutate(unique_id_rep = paste(prop_cluster, prop_structure, rep, sep = "_"))
#Now loop through rest
for(i in 2:length(dat_cells)){
  
  temp <- rbindlist(dat_cells[[i]]) %>%
    mutate(unique_id_rep = paste(prop_cluster, prop_structure, rep, sep = "_"))
  
  cell_outputs <- rbind(cell_outputs, temp)
  
}

#Repeat for the non-clustered outputs
cell_outputs2 <- rbindlist(dat_cells2[[1]]) %>%
  mutate(unique_id_rep = paste(prop_cluster, prop_structure, rep, sep = "_"))

for(i in 2:length(dat_cells2)){
  
  temp <- rbindlist(dat_cells2[[i]]) %>%
    mutate(unique_id_rep = paste(prop_cluster, prop_structure, rep, sep = "_"))
  
  cell_outputs2 <- rbind(cell_outputs2, temp)
  
}

#Combine cluster and non-cluster into one dataframe and add equilibrium values of landscape
cell_outputs <- rbind(cell_outputs, cell_outputs2) %>%
  left_join(to_merge)

################
################
#Data processing
################
################
id_list <- unique(cell_outputs$unique_id_rep) #get unique landscape IDs

#Calculates transition speed for all the cells
#Just one landscape
speed_outputs <- calculate_transition_speed_cell(cell_outputs, rep_id = id_list[1])

#Then loop for the rest
for(i in 2:length(id_list)){
  
  speed_outputs <- rbind(speed_outputs, calculate_transition_speed_cell(cell_outputs, rep_id = id_list[i]))
  
}

#Saves amount of habitat and clumpiness to merge onto the speed_outputs
to_merge2 <- cell_outputs %>%
  group_by(unique_id_rep) %>%
  reframe(p_struc = first(p_struc),
          clump = first(clump))

cell_data <- speed_outputs %>%
  left_join(to_merge2) 

#Calculate transition speed for all the landscapes
#Start with one
landscape_outputs <- calculate_transition_speed_landscape(hysteresis_outputs, rep_id = id_list[1])

#Then loop the rest
for(i in 2:length(id_list)){
  
  landscape_outputs <- rbind(landscape_outputs, calculate_transition_speed_landscape(hysteresis_outputs, rep_id = id_list[i]))
  
}

landscape_data <- landscape_outputs %>%
  left_join(to_merge2)

#Finds overall max and min values for the range across scales
max_C_range <- max(c(cell_data$C_range, landscape_data$C_range)) #1.75
min_C_range <- min(c(cell_data$C_range, landscape_data$C_range)) #0.25
max_M_range <- max(c(cell_data$M_range, landscape_data$M_range)) #2
min_M_range <- min(c(cell_data$M_range, landscape_data$M_range)) #0.25

min_range <- min(min_C_range, min_M_range) #0.25
max_range <- max(max_C_range, max_M_range) #2

#Calculates abruptness for each state variable
#Normalizes so a value with min_range is 1 and a value with max_range is 0
#Cells
cell_data <- cell_data %>%
  mutate(C_abruptness = abs(1 - ((C_range - min_range) / (max_range - min_range))),
         M_abruptness = abs(1 - ((M_range - min_range) / (max_range - min_range))))
#Landscapes
landscape_data <- landscape_data %>%
  mutate(C_abruptness = 1 - ((C_range - min_range) / (max_range - min_range)),
         M_abruptness = 1 - ((M_range - min_range) / (max_range - min_range)))


#=============================================================================
#ABRUPTNESS EXAMPLE
high_a <- landscape_data[landscape_data$C_abruptness == max(landscape_data$C_abruptness),]
low_a <- landscape_data[landscape_data$M_abruptness == min(landscape_data$M_abruptness),]

coral_col <- "firebrick2"
macro_col <- "deepskyblue4"

#Low abruptness
# 0.1_0.1_10
low_a_plot <- low_a %>%
  filter(unique_id_rep == "0.1_0.1_10")
low_abrupt <- hysteresis_outputs[hysteresis_outputs$unique_id_rep == "0.1_0.1_10",]

dev.new()
plot(low_abrupt$dV[low_abrupt$high_initial_var == "C"],
     low_abrupt$end_C[low_abrupt$high_initial_var == "C"], type = 'l',
     xlim = c(0, 6), ylim = c(0, 0.6),
     ylab = "", xlab = "",
     col = coral_col, lwd = 3, cex.axis = 1.35)
points(low_abrupt$dV[low_abrupt$high_initial_var == "Mi"],
       low_abrupt$end_C[low_abrupt$high_initial_var == "Mi"], type = 'l',
       col = macro_col, lwd = 3, lty = 2)
#Points showing the C range
points(low_a_plot$C_collapse, low_abrupt$end_C[low_abrupt$dV == low_a_plot$C_collapse & low_abrupt$high_initial_var == "C"],
       cex = 2, col = coral_col, pch = 16)
points(low_a_plot$C_recover, low_abrupt$end_C[low_abrupt$dV == low_a_plot$C_recover & low_abrupt$high_initial_var == "C"],
       cex = 2, col = coral_col, pch = 16)
#Points showing M range
points(low_a_plot$M_collapse, low_abrupt$end_C[low_abrupt$dV == low_a_plot$M_collapse & low_abrupt$high_initial_var == "Mi"],
       cex = 2, col = macro_col, pch = 16)
points(low_a_plot$M_recover, low_abrupt$end_C[low_abrupt$dV == low_a_plot$M_recover & low_abrupt$high_initial_var == "Mi"],
       cex = 2, col = macro_col, pch = 16)
#Line showing C range
segments(low_a_plot$C_collapse, 0.53, low_a_plot$C_recover, 0.53, lwd = 3, col = coral_col)
#Line showing M range
segments(low_a_plot$M_collapse, 0.58, low_a_plot$M_recover, 0.58, lwd = 3, col = macro_col)
#Text showing C range
text(mean(c(low_a_plot$C_collapse, low_a_plot$C_recover)), 0.548, labels = "Range = 1.75", cex = 1.15)
#Text showing M range
text(mean(c(low_a_plot$M_collapse, low_a_plot$M_recover)), 0.598, labels = "Range = 2.00", cex = 1.15)

#Line showing eq breaks
segments(-100, low_a_plot$high_val, 100, low_a_plot$high_val, lty = 3, lwd = 2)
segments(-100, low_a_plot$low_val, 100, low_a_plot$low_val, lty = 3, lwd = 2)

#Margin text
mtext("Equilibrium coral cover", 2, line = 2.5, cex = 1.75)
mtext(expression(paste("Herbivory (", d[V], ")")), 1, line = 3.1, cex = 1.75)

#Panel Label
text(0, 0.6, "a)", cex = 2)

#Legend
legend('right', col = c(coral_col, macro_col), legend = c("High C", "High M"),
       lty = c(1,2), lwd = 2.5, cex = 1)

#High abruptness
# 0.1_0.4_4
high_a_plot <- high_a %>%
  filter(unique_id_rep == "0.1_0.4_4")
high_abrupt <- hysteresis_outputs[hysteresis_outputs$unique_id_rep == "0.1_0.4_4",]

#Makes the plot
dev.new()
plot(high_abrupt$dV[high_abrupt$high_initial_var == "C"],
     high_abrupt$end_C[high_abrupt$high_initial_var == "C"], type = 'l',
     xlim = c(0, 6), ylim = c(0, 0.6),
     ylab = "", xlab = "",
     col = coral_col, lwd = 3, cex.axis = 1.35)
points(high_abrupt$dV[high_abrupt$high_initial_var == "Mi"],
       high_abrupt$end_C[high_abrupt$high_initial_var == "Mi"], type = 'l',
       col = macro_col, lwd = 3, lty = 2)
#Points showing the C range
points(high_a_plot$C_collapse, high_abrupt$end_C[high_abrupt$dV == high_a_plot$C_collapse & high_abrupt$high_initial_var == "C"],
       cex = 2, col = coral_col, pch = 16)
points(high_a_plot$C_recover, high_abrupt$end_C[high_abrupt$dV == high_a_plot$C_recover & high_abrupt$high_initial_var == "C"],
       cex = 2, col = coral_col, pch = 16)
#Points showing M range
points(high_a_plot$M_collapse, high_abrupt$end_C[high_abrupt$dV == high_a_plot$M_collapse & high_abrupt$high_initial_var == "Mi"],
       cex = 2, col = macro_col, pch = 16)
points(high_a_plot$M_recover, high_abrupt$end_C[high_abrupt$dV == high_a_plot$M_recover & high_abrupt$high_initial_var == "Mi"],
       cex = 2, col = macro_col, pch = 16)
#Line showing C range
segments(high_a_plot$C_collapse, 0.53, high_a_plot$C_recover, 0.53, lwd = 3, col = coral_col)
#Line showing M range
segments(high_a_plot$M_collapse, 0.58, high_a_plot$M_recover, 0.58, lwd = 3, col = macro_col)
#Text showing C range
text(mean(c(high_a_plot$C_collapse, high_a_plot$C_recover)), 0.548, labels = "Range = 0.25", cex = 1.15)
#Text showing M range
text(mean(c(high_a_plot$M_collapse, high_a_plot$M_recover)), 0.598, labels = "Range = 1.25", cex = 1.15)

#Line showing eq breaks
segments(-100, high_a_plot$high_val, 100, high_a_plot$high_val, lty = 3, lwd = 2)
segments(-100, high_a_plot$low_val, 100, high_a_plot$low_val, lty = 3, lwd = 2)

#Margin text
mtext("Equilibrium coral cover", 2, line = 2.5, cex = 1.75)
mtext(expression(paste("Herbivory (", d[V], ")")), 1, line = 3.1, cex = 1.75)

#Panel Label
text(0, 0.6, "b)", cex = 2)

#Legend
legend('right', col = c(coral_col, macro_col), legend = c("High C", "High M"),
       lty = c(1,2), lwd = 2.5, cex = 1)
