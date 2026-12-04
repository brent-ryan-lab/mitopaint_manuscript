# Title: fov- mahalanobis distance mitopaint vis (mean per well) v1
# Step: 7.4
# R: 4.4.1
# Author: Sarah Franks
# Project: mitopaint manuscript
# Last edit: 04-12-2026

# load packages ####
library(data.table)
library(tidyverse)
library(colorspace)
library(cowplot)
library(ggpubr)
# set variables ####
file_name <- "mPaintDR2_N2"
raw_file_name <- "SF240627_mPaintDR2_N2"
integrate_state <- "unintegrated"
fov_info <- c(1:9)
wells_info <- list(
  WELL1 = c(2,23),
  WELL2 = c(2,9,16,23),
  WELL3 = c(2,6,10,14,18,23),
  WELL4 = c(1,5,8,11,14,17,20,23),
  WELL6 = c(2,4,6,8,10,12,13,15,17,19,21,23),
  WELL11 = NULL)
pc_use <- list(WELL1 = 2, WELL2 = 2, 
               WELL3 = 10, WELL4 = 10, WELL6 = 10, WELL11 = 10)
# set plot variables ####
# plot 1
nuc_count <- "Non-border cells Selected - Number of Objects"
point_size <- 1.5
size_axis <- 10
# plot 2-3
plot_conc <- c(1, 2, 5, 10)
conc_cols <- setNames(
  scales::hue_pal()(length(plot_conc)),
  as.character(plot_conc)
)
# plot 4
grid_plot_width <- 3
# plot 5
pca_cols <- c(
  "DMSO" = "#440154FF",
  "CCCP 1 uM" = "#238A8DFF",
  "ROT 0.05 uM" = "#FDE725FF",
  "Other" = "grey60"
)
pca_point_size <- 1.5
ellipse_level <- 0.68
ellipse_alpha <- 0.15
# create data_files for each FOV X WELL combination ####
data_files <- expand.grid(
  FOV = paste0("FOV", fov_info),
  WELL = names(pc_use),
  stringsAsFactors = FALSE
) |>
  dplyr::mutate(
    batch_name = paste(
      FOV,
      WELL,
      sep = "_"
    ),
    file_name = paste0(
      file_name,
      "_",
      batch_name
    ),
    pc_use = unlist(pc_use[WELL])
  )

# convert dataframe to named nested list
data_files <- setNames(
  purrr::map(
    seq_len(nrow(data_files)),
    function(i) {
      list(
        file_name = data_files$file_name[i],
        pc_use = data_files$pc_use[i]
      )
    }
  ),
  data_files$batch_name
)
# create function to load and subset raw data ####
load_raw <- function(filename,
                     rm_cols = c("Timepoint",
                                 "Number of Analyzed Fields",
                                 "Time [s]",
                                 "Nuclei - Number of Objects"),
                     wells_info) {
  # load raw data
  df <- as.data.frame(
    data.table::fread(
      paste0(
        "data/raw/",
        filename,
        ".csv"
      ),
      skip = "Row",
      header = TRUE
    )
  )
  # remove unwanted columns
  df <- df |>
    dplyr::select(
      -dplyr::any_of(rm_cols)
    )
  # subset data by wells_info
  well_subsets <- purrr::imap(
    wells_info,
    function(well_cols, well_name) {
      # if NULL, retain all plate columns
      if (is.null(well_cols)) {
        df_well <- df
      } else {
        # keep rows corresponding to selected plate columns
        df_well <- df |>
          dplyr::filter(
            Column %in% well_cols
          )
      }
      # return dataframe for this WELL subset
      df_well
    }
  )
  return(well_subsets)
}
# load and subset raw data for every FOV X WELL combination ####
raw <- purrr::map(
  fov_info,
  function(fov) {
    
    load_raw(
      filename = paste0(
        raw_file_name,
        "_FOV",
        fov
      ),
      wells_info = wells_info
    )
  }
)
# name FOV sublists
names(raw) <- paste0(
  "FOV",
  fov_info
)
# plot1: create function to plot nuc count x fov ####
plot_nuc_fov <- function(
    raw,
    well_name,
    nuc_count,
    point_size = 3,
    size_axis = 12
) {
  # combine data for selected WELL group across all FOVs
  plot_df <- purrr::imap_dfr(
    raw,
    function(fov_obj, fov_name) {
      
      fov_obj[[well_name]] |>
        dplyr::mutate(
          FOV = fov_name
        )
    }
  ) |>
    # keep DMSO only
    dplyr::filter(
      Compound == "DMSO"
    ) |>
    dplyr::mutate(
      FOV = factor(
        FOV,
        levels = names(raw)
      ),
      Nuclei_Count = as.numeric(
        .data[[nuc_count]]
      )
    )
  # calculate mean and SEM across DMSO wells for each FOV
  summary_df <- plot_df |>
    dplyr::group_by(
      FOV
    ) |>
    dplyr::summarise(
      n = sum(!is.na(Nuclei_Count)),
      mean = mean(
        Nuclei_Count,
        na.rm = TRUE
      ),
      sd = sd(
        Nuclei_Count,
        na.rm = TRUE
      ),
      sem = sd / sqrt(n),
      .groups = "drop"
    )
  # determine y maximum
  y_max <- max(
    c(
      plot_df$Nuclei_Count,
      summary_df$mean +
        dplyr::coalesce(summary_df$sem, 0)
    ),
    na.rm = TRUE
  )
  # number of DMSO wells represented by this group
  n_wells <- as.numeric(
    stringr::str_remove(
      well_name,
      "^WELL"
    )
  ) * 4
  # plot
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = FOV,
      y = Nuclei_Count
    )
  ) +
    # bar = mean nuclei count across DMSO wells
    ggplot2::geom_col(
      data = summary_df,
      ggplot2::aes(
        x = FOV,
        y = mean
      ),
      inherit.aes = FALSE,
      fill = "grey60",
      colour = "black",
      width = 0.8
    ) +
    # faint points = individual DMSO wells
    ggplot2::geom_point(
      position = ggplot2::position_jitter(
        width = 0.2,
        height = 0
      ),
      shape = 16,
      colour = "black",
      size = point_size,
      alpha = 0.1
    ) +
    # SEM across individual DMSO wells
    ggplot2::geom_errorbar(
      data = summary_df,
      ggplot2::aes(
        x = FOV,
        ymin = mean - sem,
        ymax = mean + sem
      ),
      inherit.aes = FALSE,
      width = 0.5,
      colour = "black",
      na.rm = TRUE
    ) +
    # y axis
    ggplot2::scale_y_continuous(
      expand = c(0, 0),
      limits = c(
        0,
        y_max * 1.05
      )
    ) +
    # x axis
    ggplot2::scale_x_discrete(
      limits = paste0("FOV", 1:9),
      labels = as.character(1:9),
      drop = FALSE
    ) +
    # labels
    ggplot2::labs(
      title = paste0(
        "N Condition Wells = ",
        n_wells/4,
        "\nN DMSO Wells = ",
        n_wells
      ),
      x = "FOV",
      y = "Nuclei Count per Well"
    ) +
    # theme
    ggpubr::theme_pubr() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        size = 12,
        face = "bold"
      ),
      axis.text = ggplot2::element_text(
        size = size_axis
      ),
      axis.title = ggplot2::element_text(
        size = size_axis
      ),
      panel.grid = ggplot2::element_blank(),
      legend.position = "none"
    )
  return(p)
}
# plot1: make plot (nuc count x fov) for each WELL group ####
plots_wells <- purrr::map(
  names(wells_info),
  function(well_name) {
    list(
      plot1 = plot_nuc_fov(
        raw = raw,
        well_name = well_name,
        nuc_count = nuc_count,
        point_size = point_size,
        size_axis = size_axis
      )
    )
  }
)
# name each sublist
names(plots_wells) <- names(wells_info)
plots_wells
# create function to load processed data ####
load_data <- function(file,
                      pc,
                      integrate_state) {
  # load df
  df <- as.data.frame(
    fread(
      paste(
        "data/processed/", file, "_data_", integrate_state ,"_redu.csv", sep = ""), 
      header = TRUE)
  )
  rownames(df) <- df$V1
  df$V1 <- NULL
  # load meta
  meta <- as.data.frame(
    fread(
      paste(
        "data/processed/", file, "_", integrate_state ,"_redu_dimred_meta.csv", sep = ""), 
      header = TRUE)
  )
  rownames(meta) <- meta$V1
  meta$V1 <- NULL
  # load md
  md <- as.data.frame(
    fread(
      paste(
        "data/processed/", file, "_mahal_summary_PC", pc, ".csv", sep = ""), 
      header = TRUE)
  )
  rownames(md) <- md$V1
  md$V1 <- NULL
  # load pca embeddings
  pca <- as.data.frame(
    fread(
      paste(
        "data/processed/", file, "_", integrate_state, "_redu_pca_embeddings.csv", sep = ""), 
      header = TRUE)
  )
  rownames(pca) <- pca$V1
  pca$V1 <- NULL
  # load pca_var
  pca_var <- as.data.frame(
    fread(
      paste(
        "data/processed/", file, "_", integrate_state, "_redu_pca_var.csv", sep = ""), 
      header = TRUE)
  )
  rownames(pca_var) <- pca_var$V1
  pca_var$V1 <- NULL
  return(list(
    df = df,
    meta = meta,
    md = md,
    pca = pca,
    pca_var = pca_var,
    file_name = file,
    pc_use = pc
  ))
}
# load processed data
# load data for each FOV x WELL combination ####
data_files <- purrr::map(
  data_files,
  function(data_file) {
    load_data(
      file = data_file$file_name,
      pc = data_file$pc_use,
      integrate_state = integrate_state
    )
  }
)

# plot2-3: create function to plot md or pvalue x fov ####
plot_md_fov <- function(
    data_files,
    well_name,
    plot_conc = c(1, 2, 5, 10),
    conc_cols,
    y_by = "md2_mean",
    point_size = 1.5,
    size_axis = 10
) {
  # combine MD results across FOVs for selected WELL group
  plot_df <- purrr::map_dfr(
    fov_info,
    function(fov) {
      batch_name <- paste0(
        "FOV",
        fov,
        "_",
        well_name
      )
      data_files[[batch_name]]$md |>
        dplyr::mutate(
          FOV = fov
        )
    }
  ) |>
    # keep CCCP concentrations of interest
    dplyr::filter(
      Compound == "CCCP",
      as.numeric(as.character(Concentration)) %in% plot_conc
    ) |>
    dplyr::mutate(
      Concentration = factor(
        as.numeric(as.character(Concentration)),
        levels = plot_conc
      ),
      FOV = as.numeric(FOV),
      md2 = as.numeric(md2),
      md2_mean = as.numeric(md2_mean),
      md2_sem = as.numeric(md2_sem),
      chi_p = as.numeric(chi_p)
    ) |>
    dplyr::arrange(
      Concentration,
      FOV
    )
  # one summary value per FOV x concentration
  mean_df <- plot_df |>
    dplyr::group_by(
      FOV,
      Concentration
    ) |>
    dplyr::summarise(
      md2_mean = dplyr::first(md2_mean),
      md2_sem = dplyr::first(md2_sem),
      chi_p = dplyr::first(chi_p),
      .groups = "drop"
    )
  # individual replicate values
  replicate_df <- plot_df |>
    dplyr::filter(
      is.finite(md2)
    )
  # number of DMSO wells
  n_wells <- as.numeric(
    stringr::str_remove(
      well_name,
      "^WELL"
    )
  ) * 4
  # calculate chi-squared cutoff
  pc_n <- data_files[[
    paste0("FOV", fov_info[1], "_", well_name)
  ]]$pc_use
  md_cutoff <- stats::qchisq(
    0.95,
    df = pc_n
  )
  # determine y values and cutoff
  if (y_by == "md2_mean") {
    y_col <- "md2_mean"
    cutoff <- md_cutoff
    y_lab <- "Mean Mahalanobis d²"
  } else if (y_by == "chi_p") {
    # replace zero p-values with smallest positive p-value
    min_pos_p <- min(
      mean_df$chi_p[
        mean_df$chi_p > 0 &
          is.finite(mean_df$chi_p)
      ],
      na.rm = TRUE
    )
    # ensure zeros remain the most significant
    zero_replacement <- min_pos_p * 0.9
    mean_df <- mean_df |>
      dplyr::mutate(
        p_plot = dplyr::if_else(
          chi_p == 0,
          zero_replacement,
          chi_p
        ),
        neg_log_p = -log10(p_plot)
      )
    y_col <- "neg_log_p"
    cutoff <- -log10(0.05)
    y_lab <- "-log10(Chi-squared p-value)"
  } else {
    stop("y_by must be 'md2_mean' or 'chi_p'")
  }
  # base plot
  p <- ggplot2::ggplot() +
    # line of best fit for each concentration
    ggplot2::geom_smooth(
      data = mean_df,
      ggplot2::aes(
        x = FOV,
        y = .data[[y_col]],
        colour = Concentration,
        group = Concentration
      ),
      method = "loess",
      span = 2,
      formula = y ~ x,
      se = FALSE,
      linewidth = 0.6,
      na.rm = TRUE
    ) +
    # significance/reference cutoff
    ggplot2::geom_hline(
      yintercept = cutoff,
      linetype = "dashed",
      colour = "grey60",
      linewidth = 0.5
    )
  # add replicate points and SEM for MD plots only
  if (y_by == "md2_mean") {
    p <- p +
      # faint black individual replicates
      ggplot2::geom_point(
        data = replicate_df,
        ggplot2::aes(
          x = FOV,
          y = md2
        ),
        position = ggplot2::position_jitter(
          width = 0.15,
          height = 0
        ),
        shape = 16,
        colour = "black",
        size = point_size,
        alpha = 0.1
      ) +
      
      # SEM error bars
      ggplot2::geom_errorbar(
        data = mean_df |>
          dplyr::filter(
            is.finite(md2_sem)
          ),
        ggplot2::aes(
          x = FOV,
          ymin = md2_mean - md2_sem,
          ymax = md2_mean + md2_sem,
          colour = Concentration
        ),
        width = 0.12,
        linewidth = 0.4,
        na.rm = TRUE
      )
  }
  # solid coloured points
  p <- p +
    ggplot2::geom_point(
      data = mean_df,
      ggplot2::aes(
        x = FOV,
        y = .data[[y_col]],
        colour = Concentration
      ),
      shape = 16,
      size = point_size + 1,
      na.rm = TRUE
    ) +
    # concentration colours
    ggplot2::scale_colour_manual(
      values = conc_cols,
      drop = FALSE
    ) +
    # x axis: FOV 1 to 9
    ggplot2::scale_x_continuous(
      breaks = fov_info,
      limits = range(fov_info)
    ) +
    ggplot2::labs(
      title = paste0(
        "N Condition Wells = ",
        n_wells / 4,
        "\nN DMSO Wells = ",
        n_wells
      ),
      x = "FOV",
      y = y_lab,
      colour = "CCCP [µM]"
    ) +
    ggpubr::theme_pubr() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        size = 12,
        face = "bold"
      ),
      axis.text = ggplot2::element_text(
        size = size_axis
      ),
      axis.title = ggplot2::element_text(
        size = size_axis
      ),
      legend.title = ggplot2::element_text(
        size = 9
      ),
      legend.text = ggplot2::element_text(
        size = 8
      ),
      legend.position = "right",
      panel.grid = ggplot2::element_blank()
    )
  # p-value axis formatting
  if (y_by == "chi_p") {
    p <- p +
      ggplot2::scale_y_continuous(
        labels = scales::label_number(
          accuracy = 0.01
        ),
        expand = ggplot2::expansion(
          mult = c(0.05, 0.05)
        )
      )
  }
  return(p)
}
# plot2-3: make plot (md or p x fov) for each WELL group ####
plots_wells <- purrr::imap(
  plots_wells,
  function(well_obj, well_name) {
    # plot2: MD for all selected CCCP concentrations
    well_obj$plot2 <- plot_md_fov(
      data_files = data_files,
      well_name = well_name,
      plot_conc = plot_conc,
      conc_cols = conc_cols,
      y_by = "md2_mean",
      point_size = point_size,
      size_axis = size_axis
    )
    # plot3: MD for CCCP 1 uM only
    well_obj$plot3 <- plot_md_fov(
      data_files = data_files,
      well_name = well_name,
      plot_conc = 1,
      conc_cols = conc_cols,
      y_by = "md2_mean",
      point_size = point_size,
      size_axis = size_axis
    )
    # plot2_p: chi-squared p-values for all selected concentrations
    well_obj$plot2_p <- plot_md_fov(
      data_files = data_files,
      well_name = well_name,
      plot_conc = plot_conc,
      conc_cols = conc_cols,
      y_by = "chi_p",
      point_size = point_size,
      size_axis = size_axis
    )
    # plot3_p: chi-squared p-values for CCCP 1 uM only
    well_obj$plot3_p <- plot_md_fov(
      data_files = data_files,
      well_name = well_name,
      plot_conc = 1,
      conc_cols = conc_cols,
      y_by = "chi_p",
      point_size = point_size,
      size_axis = size_axis
    )
    well_obj
  }
)
# plot4: create function to plot MD or p-value by concentration ####
plot_md_conc <- function(
    data_files,
    well_name,
    fov,
    y_by = "md2_mean",
    y_limits = NULL,
    point_size = 1.5,
    size_axis = 10
) {
  # identify dataset
  batch_name <- paste0(
    "FOV",
    fov,
    "_",
    well_name
  )
  # pull Mahalanobis results and PC number
  plot_df <- data_files[[batch_name]]$md
  pc_n <- data_files[[batch_name]]$pc_use
  # keep CCCP concentrations of interest
  plot_df <- plot_df |>
    dplyr::filter(
      Compound == "CCCP"
    ) |>
    dplyr::mutate(
      Concentration = as.numeric(as.character(Concentration)),
      md2_mean = as.numeric(md2_mean),
      md2_sem = as.numeric(md2_sem),
      chi_p = as.numeric(chi_p)
    ) |>
    dplyr::filter(
      is.finite(Concentration),
      Concentration > 0
    ) |>
    dplyr::arrange(
      Concentration
    )
  # calculate significance cutoff
  if (y_by == "md2_mean") {
    cutoff <- stats::qchisq(
      0.95,
      df = pc_n
    )
    plot_df <- plot_df |>
      dplyr::mutate(
        y_plot = md2_mean,
        y_sem = md2_sem
      )
    y_lab <- "Mean Mahalanobis d²"
  } else if (y_by == "chi_p") {
    cutoff <- -log10(0.05)
    # replace zero p-values to avoid infinite values
    positive_p <- plot_df$chi_p[
      plot_df$chi_p > 0 &
        is.finite(plot_df$chi_p)
    ]
    min_pos_p <- if (length(positive_p) > 0) {
      min(positive_p)
    } else {
      .Machine$double.xmin
    }
    plot_df <- plot_df |>
      dplyr::mutate(
        p_plot = dplyr::if_else(
          chi_p == 0,
          0.9 * min_pos_p,
          chi_p
        ),
        y_plot = -log10(p_plot),
        y_sem = NA_real_
      )
    y_lab <- "-log10(Chi-squared p-value)"
  } else {
    stop("y_by must be 'md2_mean' or 'chi_p'")
  }
  # determine point and error-bar colours
  plot_df <- plot_df |>
    dplyr::mutate(
      point_col = dplyr::if_else(
        y_plot >= cutoff,
        "black",
        "grey60"
      )
    )
  # keep one summary observation per concentration
  summary_df <- plot_df |>
    dplyr::group_by(Concentration) |>
    dplyr::summarise(
      y_plot = dplyr::first(y_plot),
      y_sem = dplyr::first(y_sem),
      point_col = dplyr::first(point_col),
      .groups = "drop"
    )
  # plot
  p <- ggplot2::ggplot(
    summary_df,
    ggplot2::aes(
      x = Concentration,
      y = y_plot
    )
  ) +
    # red dashed significance threshold
    ggplot2::geom_hline(
      yintercept = cutoff,
      linetype = "dashed",
      colour = "red",
      linewidth = 0.5
    ) +
    # SEM error bars
    ggplot2::geom_errorbar(
      data = summary_df |>
        dplyr::filter(
          is.finite(y_sem)
        ),
      ggplot2::aes(
        ymin = y_plot - y_sem,
        ymax = y_plot + y_sem,
        colour = point_col
      ),
      width = 0.15,
      linewidth = 0.4,
      na.rm = TRUE
    ) +
    # points
    ggplot2::geom_point(
      ggplot2::aes(
        colour = point_col
      ),
      size = point_size + 1
    ) +
    # use actual colours
    ggplot2::scale_colour_identity() +
    
    # log10 concentration axis
    ggplot2::scale_x_log10(
      breaks = c(1, 3, 10, 30),
      labels = scales::label_number(
        accuracy = 1
      )
    ) +
    # shared y-axis limits
    ggplot2::coord_cartesian(
      ylim = y_limits
    ) +
    
    # labels
    ggplot2::labs(
      title = paste0(fov, " FOV"),
      x = "CCCP Concentration (µM)",
      y = y_lab
    ) +
    
    ggpubr::theme_pubr() +
    
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        size = 10,
        face = "bold"
      ),
      axis.text.x = ggplot2::element_text(
        size = size_axis,
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      axis.text = ggplot2::element_text(
        size = size_axis
      ),
      axis.title = ggplot2::element_text(
        size = size_axis
      ),
      panel.grid = ggplot2::element_blank(),
      legend.position = "none"
    )
  
  return(p)
}
# plot4: create function to make grid of MD or p-value plots ####
plot_md_conc_grid <- function(
    data_files,
    well_name,
    fov_info,
    y_by = "md2_mean",
    point_size = 1.5,
    size_axis = 10
) {
  
  # combine all FOV data for this WELL group
  all_md <- purrr::map_dfr(
    fov_info,
    function(fov) {
      
      batch_name <- paste0(
        "FOV",
        fov,
        "_",
        well_name
      )
      
      data_files[[batch_name]]$md |>
        dplyr::filter(
          Compound == "CCCP"
        )
    }
  )
  
  # determine shared y-axis limits
  if (y_by == "md2_mean") {
    
    # include SEM so error bars are not cut off
    y_max <- max(
      all_md$md2_mean +
        dplyr::coalesce(all_md$md2_sem, 0),
      na.rm = TRUE
    )
    
    # include chi-squared cutoff
    pc_n <- data_files[[
      paste0("FOV", fov_info[1], "_", well_name)
    ]]$pc_use
    
    cutoff <- stats::qchisq(
      0.95,
      df = pc_n
    )
    
    y_max <- max(
      y_max,
      cutoff
    )
    
  } else if (y_by == "chi_p") {
    
    # collect positive p-values
    positive_p <- all_md$chi_p[
      all_md$chi_p > 0 &
        is.finite(all_md$chi_p)
    ]
    
    # handle zero p-values
    min_pos_p <- if (length(positive_p) > 0) {
      min(positive_p)
    } else {
      .Machine$double.xmin
    }
    
    # replace zero p-values
    p_plot <- ifelse(
      all_md$chi_p == 0,
      0.9 * min_pos_p,
      all_md$chi_p
    )
    
    # maximum -log10(p)
    y_max <- max(
      -log10(p_plot),
      -log10(0.05),
      na.rm = TRUE
    )
    
  } else {
    
    stop("y_by must be 'md2_mean' or 'chi_p'")
  }
  
  # shared limits for all nine subplots
  y_limits <- c(
    0,
    y_max * 1.05
  )
  
  # make one subplot per FOV
  fov_plots <- purrr::map(
    fov_info,
    ~ plot_md_conc(
      data_files = data_files,
      well_name = well_name,
      fov = .x,
      y_by = y_by,
      y_limits = y_limits,
      point_size = point_size,
      size_axis = size_axis
    )
  )
  
  # align subplots
  aligned_plots <- cowplot::align_plots(
    plotlist = fov_plots,
    align = "hv",
    axis = "tblr"
  )
  
  # make 3 x 3 grid
  grid <- cowplot::plot_grid(
    plotlist = aligned_plots,
    ncol = grid_plot_width
  )
  
  # determine number of wells
  n_condition_wells <- as.numeric(
    stringr::str_remove(
      well_name,
      "^WELL"
    )
  )
  
  n_dmso_wells <- n_condition_wells * 4
  
  # add title above entire grid
  grid <- cowplot::ggdraw() +
    
    cowplot::draw_label(
      paste0(
        "N Condition Wells = ",
        n_condition_wells,
        "    |    N DMSO Wells = ",
        n_dmso_wells
      ),
      x = 0.5,
      y = 0.98,
      hjust = 0.5,
      fontface = "bold",
      size = 14
    ) +
    
    cowplot::draw_plot(
      grid,
      x = 0,
      y = 0,
      width = 1,
      height = 0.94
    )
  
  return(grid)
}
# plot4: make MD and p-value dose-response grids ####
plots_wells <- purrr::imap(
  plots_wells,
  function(well_obj, well_name) {
    
    # plot4_md: MD vs all CCCP concentrations
    well_obj$plot4_md <- plot_md_conc_grid(
      data_files = data_files,
      well_name = well_name,
      fov_info = fov_info,
      y_by = "md2_mean",
      point_size = point_size,
      size_axis = size_axis
    )
    
    # plot4_p: -log10(p) vs all CCCP concentrations
    well_obj$plot4_p <- plot_md_conc_grid(
      data_files = data_files,
      well_name = well_name,
      fov_info = fov_info,
      y_by = "chi_p",
      point_size = point_size,
      size_axis = size_axis
    )
    
    well_obj
  }
)
# plot5: create function to plot PCA for one FOV ####
plot_pca_fov <- function(
    data_files,
    well_name,
    fov,
    pca_cols,
    point_size = 1.5,
    size_axis = 10,
    ellipse_level = 0.95,
    ellipse_alpha = 0.15
) {
  
  # identify dataset
  batch_name <- paste0(
    "FOV",
    fov,
    "_",
    well_name
  )
  
  # pull data
  batch_obj <- data_files[[batch_name]]
  
  meta <- batch_obj$meta
  pca <- batch_obj$pca
  pca_var <- batch_obj$pca_var
  
  # align metadata to PCA embeddings
  meta <- meta[
    rownames(pca),
    ,
    drop = FALSE
  ]
  
  # combine PCA embeddings and metadata
  plot_df <- pca |>
    dplyr::select(
      PC_1,
      PC_2
    ) |>
    cbind(meta) |>
    dplyr::mutate(
      Compound = as.character(Compound),
      Concentration = as.numeric(
        as.character(Concentration)
      ),
      
      # identify highlighted conditions
      Condition_label = dplyr::case_when(
        Compound == "DMSO" ~ "DMSO",
        
        Compound == "CCCP" &
          dplyr::near(Concentration, 1) ~ "CCCP 1 uM",
        
        Compound == "ROT" &
          dplyr::near(Concentration, 0.05) ~ "ROT 0.05 uM",
        
        TRUE ~ "Other"
      ),
      
      # plotting order: grey points first
      plot_order = dplyr::case_when(
        Condition_label == "Other" ~ 1,
        Condition_label == "DMSO" ~ 2,
        TRUE ~ 3
      )
    ) |>
    dplyr::arrange(
      plot_order
    )
  
  # subset DMSO profiles for ellipse
  dmso_df <- plot_df |>
    dplyr::filter(
      Condition_label == "DMSO"
    )
  
  # axis labels with explained variance
  x_lab <- paste0(
    "PC_1 (",
    round(
      pca_var$Percent_Variance[1],
      2
    ),
    "%)"
  )
  
  y_lab <- paste0(
    "PC_2 (",
    round(
      pca_var$Percent_Variance[2],
      2
    ),
    "%)"
  )
  
  # base plot
  p <- ggplot2::ggplot()
  
  # add DMSO ellipse first
  if (
    nrow(dmso_df) >= 3 &&
    all(is.finite(dmso_df$PC_1)) &&
    all(is.finite(dmso_df$PC_2))
  ) {
    
    p <- p +
      ggplot2::stat_ellipse(
        data = dmso_df,
        ggplot2::aes(
          x = PC_1,
          y = PC_2
        ),
        type = "norm",
        level = ellipse_level,
        geom = "polygon",
        fill = pca_cols[["DMSO"]],
        colour = pca_cols[["DMSO"]],
        alpha = ellipse_alpha,
        linewidth = 0.4
      )
  }
  
  # add points on top of ellipse
  p <- p +
    ggplot2::geom_point(
      data = plot_df,
      ggplot2::aes(
        x = PC_1,
        y = PC_2,
        colour = Condition_label
      ),
      size = point_size
    )
  
  # finish plot
  p +
    ggplot2::scale_colour_manual(
      values = pca_cols,
      breaks = c(
        "DMSO",
        "CCCP 1 uM",
        "ROT 0.05 uM",
        "Other"
      ),
      drop = FALSE
    ) +
    
    ggplot2::labs(
      title = paste0(
        fov,
        " FOV"
      ),
      x = x_lab,
      y = y_lab,
      colour = "Condition"
    ) +
    
    ggpubr::theme_pubr() +
    
    ggplot2::theme(
      aspect.ratio = 1,
      
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        size = 10,
        face = "bold"
      ),
      
      axis.text = ggplot2::element_text(
        size = 7
      ),
      
      axis.title = ggplot2::element_text(
        size = 7
      ),
      
      legend.title = ggplot2::element_text(
        size = 8
      ),
      
      legend.text = ggplot2::element_text(
        size = 7
      ),
      
      legend.position = "right",
      panel.grid = ggplot2::element_blank()
    )
}
# plot5: create function to make PCA grid ####
plot_pca_fov_grid <- function(
    data_files,
    well_name,
    fov_info,
    pca_cols,
    point_size = 1.5,
    size_axis = 10,
    ellipse_level = 0.95,
    ellipse_alpha = 0.15
) {
  
  # make one PCA subplot per FOV
  fov_plots <- purrr::map(
    fov_info,
    ~ plot_pca_fov(
      data_files = data_files,
      well_name = well_name,
      fov = .x,
      pca_cols = pca_cols,
      point_size = point_size,
      size_axis = size_axis,
      ellipse_level = ellipse_level,
      ellipse_alpha = ellipse_alpha
    )
  )
  
  # align subplots
  aligned_plots <- cowplot::align_plots(
    plotlist = fov_plots,
    align = "hv",
    axis = "tblr"
  )
  
  # make 3 x 3 grid
  grid <- cowplot::plot_grid(
    plotlist = aligned_plots,
    ncol = 3
  )
  
  # determine number of condition wells
  n_condition_wells <- as.numeric(
    stringr::str_remove(
      well_name,
      "^WELL"
    )
  )
  
  n_dmso_wells <- n_condition_wells * 4
  
  # add overall grid title
  grid <- cowplot::ggdraw() +
    
    cowplot::draw_label(
      paste0(
        "N Condition Wells = ",
        n_condition_wells,
        "    |    N DMSO Wells = ",
        n_dmso_wells
      ),
      x = 0.5,
      y = 0.98,
      hjust = 0.5,
      fontface = "bold",
      size = 14
    ) +
    
    cowplot::draw_plot(
      grid,
      x = 0,
      y = 0,
      width = 1,
      height = 0.94
    )
  
  return(grid)
}
# plot5: make PCA grids for each WELL group ####
plots_wells <- purrr::imap(
  plots_wells,
  function(well_obj, well_name) {
    
    well_obj$plot5 <- plot_pca_fov_grid(
      data_files = data_files,
      well_name = well_name,
      fov_info = fov_info,
      pca_cols = pca_cols,
      point_size = pca_point_size,
      size_axis = size_axis,
      ellipse_level = ellipse_level,
      ellipse_alpha = ellipse_alpha
    )
    
    well_obj
  }
)

# plot6: calculate number of retained features per FOV x WELL ####

plot6_df <- purrr::imap_dfr(
  data_files,
  function(batch_obj, batch_name) {
    
    tibble::tibble(
      FOV = as.numeric(
        stringr::str_extract(
          batch_name,
          "(?<=FOV)\\d+"
        )
      ),
      
      WELL = stringr::str_extract(
        batch_name,
        "WELL\\d+"
      ),
      
      n_features = ncol(
        batch_obj$df
      )
    )
  }
) |>
  dplyr::mutate(
    # convert WELL1, WELL2, etc. to 1, 2, etc.
    WELL = factor(
      as.numeric(
        stringr::str_remove(
          WELL,
          "^WELL"
        )
      ),
      levels = as.numeric(
        stringr::str_remove(
          names(wells_info),
          "^WELL"
        )
      )
    )
  ) |>
  dplyr::arrange(
    WELL,
    FOV
  )
# plot6: number of retained features x FOV ####

plots_wells$plot6 <- ggplot2::ggplot(
  plot6_df,
  ggplot2::aes(
    x = FOV,
    y = n_features,
    colour = WELL,
    group = WELL
  )
) +
  
  # lines connecting points within each WELL group
  ggplot2::geom_line(
    linewidth = 0.6
  ) +
  
  # individual points
  ggplot2::geom_point(
    size = point_size
  ) +
  
  # x axis: FOV 1 to 9
  ggplot2::scale_x_continuous(
    breaks = fov_info,
    limits = range(fov_info)
  ) +
  
  # labels
  ggplot2::labs(
    x = "FOV",
    y = "Number of Retained Features",
    colour = "N Condition Wells"
  ) +
  
  # theme
  ggpubr::theme_pubr() +
  
  ggplot2::theme(
    axis.text = ggplot2::element_text(
      size = size_axis
    ),
    axis.title = ggplot2::element_text(
      size = size_axis
    ),
    legend.title = ggplot2::element_text(
      size = 10
    ),
    legend.text = ggplot2::element_text(
      size = 9
    ),
    legend.position = "right",
    panel.grid = ggplot2::element_blank()
  )

plots_wells$plot6
# combine MD data across all FOV x WELL combinations ####
md_all <- purrr::imap_dfr(
  data_files,
  function(batch_obj, batch_name) {
    
    batch_obj$md |>
      dplyr::mutate(
        FOV = as.numeric(
          stringr::str_extract(
            batch_name,
            "(?<=FOV)\\d+"
          )
        ),
        WELL = as.numeric(
          stringr::str_extract(
            batch_name,
            "(?<=WELL)\\d+"
          )
        ),
        pc_use = batch_obj$pc_use
      )
  }
) |>
  dplyr::mutate(
    Concentration = as.numeric(as.character(Concentration)),
    md2 = as.numeric(md2),
    md2_mean = as.numeric(md2_mean),
    md2_sem = as.numeric(md2_sem),
    chi_p = as.numeric(chi_p)
  )
# create function to plot MD or p-value x WELL ####
plot_md_well <- function(
    md_all,
    fov,
    plot_conc = c(1, 2, 5, 10),
    y_by = "md2_mean",
    conc_cols,
    point_size = 1.5,
    size_axis = 10
) {
  
  # subset one FOV and selected CCCP concentrations
  plot_df <- md_all |>
    dplyr::filter(
      FOV == fov,
      Compound == "CCCP",
      Concentration %in% plot_conc
    ) |>
    dplyr::mutate(
      Concentration = factor(
        Concentration,
        levels = plot_conc
      )
    )
  
  # one mean per WELL x concentration
  mean_df <- plot_df |>
    dplyr::group_by(
      WELL,
      Concentration
    ) |>
    dplyr::summarise(
      md2_mean = dplyr::first(md2_mean),
      md2_sem = dplyr::first(md2_sem),
      chi_p = dplyr::first(chi_p),
      .groups = "drop"
    )
  
  # determine y values
  if (y_by == "md2_mean") {
    
    mean_df$y_plot <- mean_df$md2_mean
    y_lab <- "Mean Mahalanobis d²"
    
  } else if (y_by == "chi_p") {
    
    # minimum positive p-value
    positive_p <- mean_df$chi_p[
      mean_df$chi_p > 0 &
        is.finite(mean_df$chi_p)
    ]
    
    min_pos_p <- if (length(positive_p) > 0) {
      min(positive_p)
    } else {
      .Machine$double.xmin
    }
    
    # transform p-values
    mean_df <- mean_df |>
      dplyr::mutate(
        p_plot = dplyr::if_else(
          chi_p == 0,
          0.9 * min_pos_p,
          chi_p
        ),
        y_plot = -log10(p_plot)
      )
    
    y_lab <- "-log10(Chi-squared p-value)"
    
  } else {
    stop("y_by must be 'md2_mean' or 'chi_p'")
  }
  
  # base plot
  p <- ggplot2::ggplot() +
    
    ggplot2::geom_line(
      data = mean_df,
      ggplot2::aes(
        x = WELL,
        y = y_plot,
        colour = Concentration,
        group = Concentration
      ),
      linewidth = 0.6
    )
  
  # significance threshold for -log10(p)
  if (y_by == "chi_p") {
    p <- p +
      ggplot2::geom_hline(
        yintercept = -log10(0.05),
        linetype = "dashed",
        colour = "grey60",
        linewidth = 0.5
      )
  }
  
  # add replicate points and SEM for MD plots
  if (y_by == "md2_mean") {
    
    p <- p +
      
      # faint individual replicate points
      ggplot2::geom_point(
        data = plot_df,
        ggplot2::aes(
          x = WELL,
          y = md2
        ),
        position = ggplot2::position_jitter(
          width = 0.15,
          height = 0
        ),
        shape = 16,
        colour = "black",
        size = point_size,
        alpha = 0.1,
        na.rm = TRUE
      ) +
      
      # SEM error bars
      ggplot2::geom_errorbar(
        data = mean_df |>
          dplyr::filter(is.finite(md2_sem)),
        ggplot2::aes(
          x = WELL,
          ymin = md2_mean - md2_sem,
          ymax = md2_mean + md2_sem,
          colour = Concentration
        ),
        width = 0.15,
        linewidth = 0.4
      )
  }
  
  # solid coloured mean points
  p +
    ggplot2::geom_point(
      data = mean_df,
      ggplot2::aes(
        x = WELL,
        y = y_plot,
        colour = Concentration
      ),
      shape = 16,
      size = point_size + 1,
      na.rm = TRUE
    ) +
    
    ggplot2::scale_colour_manual(
      values = conc_cols,
      drop = FALSE
    ) +
    
    ggplot2::scale_x_continuous(
      breaks = c(1, 2, 3, 4, 6, 11)
    ) +
    
    ggplot2::labs(
      title = paste0(fov, " FOV"),
      x = "N Condition Wells",
      y = y_lab,
      colour = "CCCP [µM]"
    ) +
    
    ggpubr::theme_pubr() +
    
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        size = 12,
        face = "bold"
      ),
      axis.text = ggplot2::element_text(
        size = size_axis
      ),
      axis.title = ggplot2::element_text(
        size = size_axis
      ),
      legend.title = ggplot2::element_text(size = 9),
      legend.text = ggplot2::element_text(size = 8),
      legend.position = "right",
      panel.grid = ggplot2::element_blank()
    )
}
# initialise plots_fov
plots_fov <- setNames(
  vector("list", length(fov_info)),
  paste0("FOV", fov_info)
)

# make plots
plots_fov <- purrr::imap(
  plots_fov,
  function(fov_obj, fov_name) {
    
    fov <- as.numeric(
      stringr::str_remove(fov_name, "^FOV")
    )
    
    fov_obj$plot2_md <- plot_md_well(
      md_all, fov,
      plot_conc = plot_conc,
      y_by = "md2_mean",
      conc_cols = conc_cols
    )
    
    fov_obj$plot3_md <- plot_md_well(
      md_all, fov,
      plot_conc = 1,
      y_by = "md2_mean",
      conc_cols = conc_cols
    )
    
    fov_obj$plot2_p <- plot_md_well(
      md_all, fov,
      plot_conc = plot_conc,
      y_by = "chi_p",
      conc_cols = conc_cols
    )
    
    fov_obj$plot3_p <- plot_md_well(
      md_all, fov,
      plot_conc = 1,
      y_by = "chi_p",
      conc_cols = conc_cols
    )
    
    fov_obj
  }
)
# create function to make MD or p-value grid by WELL ####
plot_md_conc_grid_fov <- function(
    data_files,
    fov,
    wells_info,
    y_by = "md2_mean",
    point_size = 1.5,
    size_axis = 10
) {
  
  # make one subplot per WELL group
  well_plots <- purrr::map(
    names(wells_info),
    ~ plot_md_conc(
      data_files = data_files,
      well_name = .x,
      fov = fov,
      y_by = y_by,
      point_size = point_size,
      size_axis = size_axis
    ) +
      ggplot2::labs(
        title = paste0(
          stringr::str_remove(.x, "^WELL"),
          " Wells"
        )
      )
  )
  
  # make grid
  grid <- cowplot::plot_grid(
    plotlist = well_plots,
    ncol = 3,
    align = "hv",
    axis = "tblr"
  )
  
  # add overall title
  cowplot::ggdraw() +
    cowplot::draw_label(
      paste0(fov, " FOV"),
      x = 0.5,
      y = 0.98,
      fontface = "bold",
      size = 14
    ) +
    cowplot::draw_plot(
      grid,
      x = 0,
      y = 0,
      width = 1,
      height = 0.94
    )
}
# add plot4 grids to plots_fov ####
plots_fov <- purrr::imap(
  plots_fov,
  function(fov_obj, fov_name) {
    
    fov <- as.numeric(
      stringr::str_remove(fov_name, "^FOV")
    )
    
    fov_obj$plot4_md <- plot_md_conc_grid_fov(
      data_files = data_files,
      fov = fov,
      wells_info = wells_info,
      y_by = "md2_mean"
    )
    
    fov_obj$plot4_p <- plot_md_conc_grid_fov(
      data_files = data_files,
      fov = fov,
      wells_info = wells_info,
      y_by = "chi_p"
    )
    
    fov_obj
  }
)
# create function to make PCA grid by WELL ####
plot_pca_well_grid <- function(
    data_files,
    fov,
    wells_info,
    pca_cols,
    point_size = 1.5,
    size_axis = 10,
    ellipse_level = 0.95,
    ellipse_alpha = 0.15
) {
  
  # make one PCA subplot per WELL group
  well_plots <- purrr::map(
    names(wells_info),
    ~ plot_pca_fov(
      data_files = data_files,
      well_name = .x,
      fov = fov,
      pca_cols = pca_cols,
      point_size = point_size,
      size_axis = size_axis,
      ellipse_level = ellipse_level,
      ellipse_alpha = ellipse_alpha
    ) +
      ggplot2::labs(
        title = paste0(
          stringr::str_remove(.x, "^WELL"),
          " Wells"
        )
      )
  )
  
  # arrange into 3 x 2 grid
  grid <- cowplot::plot_grid(
    plotlist = well_plots,
    ncol = 3,
    align = "hv",
    axis = "tblr"
  )
  
  # overall FOV title
  cowplot::ggdraw() +
    cowplot::draw_label(
      paste0(fov, " FOV"),
      x = 0.5,
      y = 0.98,
      fontface = "bold",
      size = 14
    ) +
    cowplot::draw_plot(
      grid,
      x = 0,
      y = 0,
      width = 1,
      height = 0.94
    )
}
# add plot5 to plots_fov ####
plots_fov <- purrr::imap(
  plots_fov,
  function(fov_obj, fov_name) {
    
    fov <- as.numeric(
      stringr::str_remove(fov_name, "^FOV")
    )
    
    fov_obj$plot5 <- plot_pca_well_grid(
      data_files = data_files,
      fov = fov,
      wells_info = wells_info,
      pca_cols = pca_cols,
      point_size = pca_point_size,
      size_axis = size_axis,
      ellipse_level = ellipse_level,
      ellipse_alpha = ellipse_alpha
    )
    
    fov_obj
  }
)
# create function to save nested plots ####
save_nested_plots <- function(
    plot_list,
    group_names,
    file_name,
    output_dir = "outputs/figures/",
    plot_width = 8,
    plot_height = 4,
    grid_width = 10,
    grid_height = 10
) {
  
  # identify plots requiring grid dimensions
  grid_plots <- c(
    "plot4_md",
    "plot4_p",
    "plot5"
  )
  
  # loop through each WELL or FOV group
  purrr::iwalk(
    plot_list[group_names],
    function(group_obj, group_name) {
      
      # loop through every plot within group
      purrr::iwalk(
        group_obj,
        function(plot, plot_name) {
          
          # determine whether plot is a grid
          is_grid <- plot_name %in% grid_plots
          
          # construct filename
          output_file <- paste0(
            output_dir,
            file_name,
            "_",
            group_name,
            "_",
            plot_name,
            ".pdf"
          )
          
          # save plot
          ggplot2::ggsave(
            filename = output_file,
            plot = plot,
            width = if (is_grid) grid_width else plot_width,
            height = if (is_grid) grid_height else plot_height,
            units = "in",
            dpi = 300
          )
        }
      )
    }
  )
}
# save plots_wells ####
save_nested_plots(
  plot_list = plots_wells,
  group_names = names(wells_info),
  file_name = file_name,
  plot_width = 6,
  plot_height = 4,
  grid_width = 10,
  grid_height = 10
)
# save plots_fov ####
save_nested_plots(
  plot_list = plots_fov,
  group_names = paste0("FOV", fov_info),
  file_name = file_name,
  plot_width = 6,
  plot_height = 4,
  grid_width = 10,
  grid_height = 6
)
# save plot6 ####
ggplot2::ggsave(
  filename = paste0(
    "outputs/figures/",
    file_name,
    "_plot6.pdf"
  ),
  plot = plots_wells$plot6,
  width = 6,
  height = 4,
  units = "in",
  dpi = 300
)
rm(list = ls())