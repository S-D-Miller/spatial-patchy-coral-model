rm(list=ls())

##############
##############
#Loads in necessary packages
##############
##############
library(tidyverse)
library(data.table)
source("scripts\\model_functions.R")

########
#Landscape level
########
hysteresis_outputs <- read.csv("data\\nocluster_outputs_default_params.csv")
hysteresis_outputs$unique_id_rep <- paste(hysteresis_outputs$prop_cluster, hysteresis_outputs$prop_structure, hysteresis_outputs$rep, sep = "_")
hysteresis_outputs_cluster <- read.csv("data\\cluster_outputs_default_params.csv")
hysteresis_outputs_cluster$unique_id_rep <- paste(hysteresis_outputs_cluster$prop_cluster, hysteresis_outputs_cluster$prop_structure, hysteresis_outputs_cluster$rep, sep = "_")
hysteresis_outputs <- rbind(hysteresis_outputs, hysteresis_outputs_cluster)
#Uniform landscape
uniform_hysteresis <- read.csv("data\\uniform_outputs_default_params.csv")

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

#Finds overall max and min values for the range across scales
max_C_range <- max(c(cell_data$C_range, landscape_outputs$C_range)) #1.75
min_C_range <- min(c(cell_data$C_range, landscape_outputs$C_range)) #0.25
max_M_range <- max(c(cell_data$M_range, landscape_outputs$M_range)) #2
min_M_range <- min(c(cell_data$M_range, landscape_outputs$M_range)) #0.25

min_range <- min(min_C_range, min_M_range) #0.25
max_range <- max(max_C_range, max_M_range) #2

#Calculates abruptness for each state variable
#Normalizes so a value with min_range is 1 and a value with max_range is 0
#Landscapes
landscape_data <- landscape_outputs %>%
  mutate(C_abruptness = 1 - ((C_range - min_range) / (max_range - min_range)),
         M_abruptness = 1 - ((M_range - min_range) / (max_range - min_range)))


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
  mutate(prop_possible = median_diff / (high_C - low_C))


#########################################
#MAKING FIGURES
#########################################
merged_dat <- bistable_dat %>%
  left_join(landscape_data, by = join_by(unique_id_rep))

dev.new()
plot(jitter(merged_dat$bistable_range), jitter(merged_dat$C_abruptness),
     xlab = "Multistable range", ylab = "Abruptness", cex.lab = 1.5, cex.axis = 1.25,
     ylim = c(0, 1.1))
text(1.2, 1.1, "a)", cex = 2)

dev.new()
plot(jitter(merged_dat$bistable_range), jitter(merged_dat$median_diff),
     xlab = "Multistable range", ylab = "Multistable magnitude", cex.lab = 1.5, cex.axis = 1.25,
     ylim = c(0, 0.5))
text(1.2, 0.5, "b)", cex = 2)

dev.new()
plot(jitter(merged_dat$median_diff), jitter(merged_dat$C_abruptness),
     xlab = "Multistable magnitude", ylab = "Abruptness", cex.lab = 1.5, cex.axis = 1.25,
     ylim = c(0, 1.1))
text(0.035, 1.1, "c)", cex = 2)
