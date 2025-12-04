#' Calculate Water Quality Index (WQI) using Ci–Pi classification
#'
#' This function computes a weighted arithmetic Water Quality Index
#' following the Ci–Pi thresholds used in the Yellow River study.
#'
#' @param data A data.frame containing water quality variables.
#' @param id_col Name of the ID column (default "SampleID").
#'
#' @return A tibble with two columns: ID column and WQI value.
#' @export
calc_wqi <- function(data, id_col = "SampleID") {

  requireNamespace("dplyr", quietly = TRUE)
  requireNamespace("tidyr", quietly = TRUE)
  requireNamespace("tibble", quietly = TRUE)
  requireNamespace("rlang", quietly = TRUE)

  dplyr  <- asNamespace("dplyr")
  tidyr  <- asNamespace("tidyr")
  tibble <- asNamespace("tibble")

  # ==== 内置 Ci / Pi 阈值表 (Table S1) ===========================================
  wqi_rules <- tibble::tribble(
    ~Parameter, ~Pi, ~Ci, ~lower,  ~upper,
    # pH
    "pH",1,100,7.0,7.0,
    "pH",1,90,7.0,8.0,
    "pH",1,80,7.0,8.5,
    "pH",1,70,7.0,9.0,
    "pH",1,60,6.5,7.0,
    "pH",1,50,6.0,9.5,
    "pH",1,40,5.0,10.0,
    "pH",1,30,4.0,11.0,
    "pH",1,20,3.0,12.0,
    "pH",1,10,2.0,13.0,
    "pH",1,0,1.0,14.0,

    # Cond
    "Cond",2,100,NA,0.75,
    "Cond",2,90,NA,1.00,
    "Cond",2,80,NA,1.25,
    "Cond",2,70,NA,1.50,
    "Cond",2,60,NA,2.00,
    "Cond",2,50,NA,2.50,
    "Cond",2,40,NA,3.00,
    "Cond",2,30,NA,5.00,
    "Cond",2,20,NA,8.00,
    "Cond",2,10,NA,12.00,
    "Cond",2,0,12.00,NA,

    # TSS
    "TSS",4,100,NA,20,
    "TSS",4,90,NA,40,
    "TSS",4,80,NA,60,
    "TSS",4,70,NA,80,
    "TSS",4,60,NA,100,
    "TSS",4,50,NA,120,
    "TSS",4,40,NA,160,
    "TSS",4,30,NA,240,
    "TSS",4,20,NA,320,
    "TSS",4,10,NA,400,
    "TSS",4,0,400,NA,

    # NH4
    "NH4",3,100,NA,0.01,
    "NH4",3,90,NA,0.05,
    "NH4",3,80,NA,0.10,
    "NH4",3,70,NA,0.20,
    "NH4",3,60,NA,0.30,
    "NH4",3,50,NA,0.40,
    "NH4",3,40,NA,0.50,
    "NH4",3,30,NA,0.75,
    "NH4",3,20,NA,1.00,
    "NH4",3,10,NA,1.25,
    "NH4",3,0,1.25,NA,

    # WT
    "WT",1,100,16,21,
    "WT",1,90,15,22,
    "WT",1,80,14,24,
    "WT",1,70,12,26,
    "WT",1,60,10,28,
    "WT",1,50,5,30,
    "WT",1,40,0,32,
    "WT",1,30,-2,36,
    "WT",1,20,-4,40,
    "WT",1,10,-6,45,
    "WT",1,0,45,NA,
    "WT",1,0,NA,-6,

    # CODMn
    "CODMn",3,100,NA,5,
    "CODMn",3,90,NA,10,
    "CODMn",3,80,NA,20,
    "CODMn",3,70,NA,30,
    "CODMn",3,60,NA,40,
    "CODMn",3,50,NA,50,
    "CODMn",3,40,NA,60,
    "CODMn",3,30,NA,80,
    "CODMn",3,20,NA,100,
    "CODMn",3,10,NA,150,
    "CODMn",3,0,150,NA,

    # CODCr
    "CODCr",3,100,NA,0.5,
    "CODCr",3,90,NA,2.0,
    "CODCr",3,80,NA,3.0,
    "CODCr",3,70,NA,4.0,
    "CODCr",3,60,NA,5.0,
    "CODCr",3,50,NA,6.0,
    "CODCr",3,40,NA,8.0,
    "CODCr",3,30,NA,10.0,
    "CODCr",3,20,NA,12.0,
    "CODCr",3,10,NA,15.0,
    "CODCr",3,0,15.0,NA,

    # Tur
    "Tur",2,100,NA,5,
    "Tur",2,90,NA,10,
    "Tur",2,80,NA,15,
    "Tur",2,70,NA,20,
    "Tur",2,60,NA,25,
    "Tur",2,50,NA,30,
    "Tur",2,40,NA,40,
    "Tur",2,30,NA,60,
    "Tur",2,20,NA,80,
    "Tur",2,10,NA,100,
    "Tur",2,0,100,NA,

    # F-
    "F",2,100,NA,0.5,
    "F",2,90,NA,0.6,
    "F",2,80,NA,0.7,
    "F",2,70,NA,0.8,
    "F",2,60,NA,0.9,
    "F",2,50,NA,1.0,
    "F",2,40,NA,1.2,
    "F",2,30,NA,1.5,
    "F",2,20,NA,1.7,
    "F",2,10,NA,2.0,
    "F",2,0,2.0,NA,

    # TN
    "TN",2,100,NA,0.10,
    "TN",2,90,NA,0.20,
    "TN",2,80,NA,0.35,
    "TN",2,70,NA,0.50,
    "TN",2,60,NA,0.75,
    "TN",2,50,NA,1.00,
    "TN",2,40,NA,1.25,
    "TN",2,30,NA,1.50,
    "TN",2,20,NA,1.75,
    "TN",2,10,NA,2.00,
    "TN",2,0,2.00,NA,

    # TP
    "TP",1,100,NA,0.01,
    "TP",1,90,NA,0.02,
    "TP",1,80,NA,0.05,
    "TP",1,70,NA,0.10,
    "TP",1,60,NA,0.15,
    "TP",1,50,NA,0.20,
    "TP",1,40,NA,0.25,
    "TP",1,30,NA,0.30,
    "TP",1,20,NA,0.35,
    "TP",1,10,NA,0.40,
    "TP",1,0,0.40,NA
  )

  # ==== 宽表 -> 长表 =================================================
  dat_long <- data |>
    tidyr$pivot_longer(
      cols = -dplyr::all_of(id_col),
      names_to  = "Parameter",
      values_to = "value"
    )

  # ==== 按区间匹配 Ci / Pi ===========================================
  dat_matched <- dat_long |>
    dplyr::left_join(wqi_rules, by = "Parameter") |>
    dplyr::filter(
      (is.na(lower) | value >= lower) &
        (is.na(upper) | value <= upper)
    ) |>
    dplyr::group_by(.data[[id_col]], Parameter) |>
    dplyr::summarise(
      Ci = max(Ci),
      Pi = max(Pi),
      .groups = "drop"
    )

  # ==== 计算 WQI =====================================================
  res <- dat_matched |>
    dplyr::group_by(.data[[id_col]]) |>
    dplyr::summarise(
      WQI = sum(Ci * Pi) / sum(Pi),
      .groups = "drop"
    )

  return(res)
}

