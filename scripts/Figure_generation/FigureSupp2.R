rm(list=ls())

##############
##############
#Loads in necessary packages
##############
##############
library(tidyverse)
source("scripts\\model_functions.R")

#============================================================================
#============================================================================
#Plot for default alpha

#Spatial parameters
disp_a <- 0.75 #alpha..dispersal kernel scale parameter
disp_b <- 3 #beta...dispersal kernel shape parameter
macro_r <- 0.013 #s_M in text...lateral growth of macroalgae
coral_r <- 0.0165 #s_C in text...lateral growth of coral
rms <- 0.5 #How much local production is kept inside focal cell

cell_n <- 15 #Number of cells in each dimension
cell_res <- 0.5 #Resolution of cells (in meters)
ps <- 1


input_landscape <- generate_inputs_from_random_landscape_no_cluster(nrow = cell_n, ncol = cell_n, resolution = cell_res,
                                                                    prop_structure = ps)
values(input_landscape) <- 1

input_grids <- generate_grids_from_raster(input_landscape, macro_r = macro_r, coral_r = coral_r,
                                          dispersal_a = disp_a, dispersal_b = disp_b, as.torus = T,
                                          lat_rebound = T, disp_kernel = "exp_power",
                                          normalize_self = rms)

disp_mat <- input_grids[[4]]

plot_raster <- input_landscape

#Find center row/col
center_row <- ceiling(cell_n / 2)
center_col <- ceiling(cell_n / 2)

#Convert to cell number
center_cell <- cellFromRowCol(plot_raster, center_row, center_col)

values(plot_raster) <- disp_mat[center_cell,]

r_transformed <- log1p(plot_raster * 20)  #Transforms for plotting

#Making custom breaks for log scale colors
orig_breaks <- c(0, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5)
trans_breaks <- log1p(orig_breaks*20)

dev.new()
par(oma = c(1,1,1,1))
plot(r_transformed, col = hcl.colors(100, "viridis"), 
     legend = T,
     plg = list(at = trans_breaks, labels = orig_breaks,
                title = "Proportion of \n production",
                cex.text = 1.25),
     pax = list(
       xat = c(0, 2, 4, 6),
       yat = c(0, 2, 4, 6),
       cex.axis = 1.5
     ))
mtext("Distance (m)", side = 2, cex = 1.5, line = 3.5)
mtext("Distance (m)", side = 1, cex = 1.5, line = 3.5)






#============================================================================
#============================================================================
#Plot for default alpha

#Spatial parameters
disp_a <- 1.5 #alpha..dispersal kernel scale parameter
disp_b <- 3 #beta...dispersal kernel shape parameter
macro_r <- 0.013 #s_M in text...lateral growth of macroalgae
coral_r <- 0.0165 #s_C in text...lateral growth of coral
rms <- 0.5 #How much local production is kept inside focal cell


cell_n <- 15 #Number of cells in each dimension
cell_res <- 0.5 #Resolution of cells (in meters)

ps <- 1

input_landscape <- generate_inputs_from_random_landscape_no_cluster(nrow = cell_n, ncol = cell_n, resolution = cell_res,
                                                                    prop_structure = ps)
values(input_landscape) <- 1

input_grids <- generate_grids_from_raster(input_landscape, macro_r = macro_r, coral_r = coral_r,
                                          dispersal_a = disp_a, dispersal_b = disp_b, as.torus = T,
                                          lat_rebound = T, disp_kernel = "exp_power",
                                          normalize_self = rms)

disp_mat <- input_grids[[4]]

plot_raster <- input_landscape

#Find center row/col
center_row <- ceiling(cell_n / 2)
center_col <- ceiling(cell_n / 2)

#Convert to cell number
center_cell <- cellFromRowCol(plot_raster, center_row, center_col)

values(plot_raster) <- disp_mat[center_cell,]

r_transformed <- log1p(plot_raster * 20)  #Transforms for plotting

#Making custom breaks for log scale colors
orig_breaks <- c(0, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5)
trans_breaks <- log1p(orig_breaks*20)

dev.new()
par(oma = c(1,1,1,1))
plot(r_transformed, col = hcl.colors(100, "viridis"), 
     legend = T,
     plg = list(at = trans_breaks, labels = orig_breaks,
                title = "Proportion of \n production"),
     cex.text = 1.25,
    pax = list(
      xat = c(0, 2, 4, 6),
      yat = c(0, 2, 4, 6),
      cex.axis = 1.5
    ))
mtext("Distance (m)", side = 2, cex = 1.5, line = 3.5)
mtext("Distance (m)", side = 1, cex = 1.5, line = 3.5)