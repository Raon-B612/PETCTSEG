## -- 00. initialize --##
rm(list = ls())
source("~/CONFIG.R")
source("~/PETCTSEG/CONFIG_PETCTSEG.R")

# set working directory
work_dir <- "C:/Temp/PETCTSRC/"
src_dir <- work_dir
# unlink(work_dir, recursive = TRUE)
dir_create(work_dir)

# quick update segmentation database
seg_db <- read_csv(path(share_dir, "seg_db.csv"), show_col_types = FALSE)
seg_db$pdate[1]

#-- 01. preprocessing --#
dcm_path <- c('G:/PETCTDCM', 'F:/PETCTDCM', 'E:/PETCTDCM') %>%
  .[dir.exists(.)] |>
  first()
dcm_df <- read_dicom_dir(from = dcm_path, to = work_dir, update = TRUE) # update mode <- covert new cases only, but always overwrite work_dir

processx::run(
  "C:/Python313/python.exe", 
  args = c("petct_batch_pipeline.py", "--workers", "12", "--overwrite"),
  wd = script_dir,         # 작업 폴더 지정
  echo = TRUE,             # 실시간 출력
  error_on_status = TRUE)  # 파이썬이 실패하면 R에서도 에러

# -- 02. segmentation --#
prepare_segmentation(src_dir = work_dir, task = "all")

#-- 03. roi_measurement and summary --#
measure_roi(src_dir = work_dir, overwrite = TRUE, interim = FALSE) #interim <- allow incomplete segmentation.
summarize_subject_measures(overwrite = TRUE)

#-- 04. distribute_processed_files --#
distribute_processed_files(gz_dir)

#-- 05. update segmentation database --#
update_seg_db()
quick_db_uptake()
