# Retrieve directories ending with department suffixes
get_filtered_dirs <- function(drive) {
  list.dirs(drive, full.names = TRUE, recursive = FALSE) %>%
    (\(x) x[str_detect(x, "[BMPVX]$")])() %>%
    normalizePath(winslash = "/", mustWork = FALSE)
}

# Import PACS Excel list
import_pacs_db <- function(src) {
  null_file <- list.files(
    share_dir,
    full.names = TRUE,
    recursive = FALSE,
    pattern = src
  ) %>%
    sort(decreasing = TRUE) %>%
    .[1]
  # Strictly preserved Korean column names
  choose.files(default = null_file) %>%
    read_xls() %>%
    rename(
      accn = `ACCESSION NUM`,
      pname = `ENG NAME`,
      pid = 등록번호,
      pdate = 검사일시,
      exam = 검사명,
      dept = 처방과,
      room = 촬영실_상세
    ) %>%
    mutate(
      pdate = str_extract(pdate, "\\d{4}-\\d{2}-\\d{2}") %>% ymd(),
      accn  = as.character(accn)
      ) %>%
    filter(!is.na(exam)) |>
    distinct()
}

# Simple vectorized approach to reorder rows from the center
reorder_from_center <- function(df) {
  n <- nrow(df)
  # Calculate the center index: floor((n + 1) / 2)
  center <- (n + 1) %/% 2
  
  # Sort indices based on absolute distance from the center,
  # then use the index itself as a tie-breaker to ensure 'center-1' comes before 'center+1'
  df_reordered <- df[order(abs(1:n - center), 1:n), ]
  
  # Reset row names for a clean output
  rownames(df_reordered) <- NULL
  return(df_reordered)
}

## convert temp_dir to arx_dir
# 작업 폴더(temp) 경로를 보관 드라이브(D: 또는 E:) 경로로 바꾼다.
# 어느 드라이브로 갈지는 검사 ID의 접두어(HC, TMJ, AN ...)로 정한다.
#   예: 'C:/Temp/PETCTSRC/HC/HCB2301234567_20230105' -> 'D:/HC/HCB2301234567_20230105'
temp_to_arx <- function(path, relative_path = 'C:/Temp/PETCTSRC/') {
  # 경로에서 검사 ID(접두어 + 장비 문자 + accession 10~13자리)를 뽑는다. 예: HCB2301234567
  id <- str_extract(path, '[A-Z0-9]+[BMPVX]\\d{10,13}')
  
  # 접두어 -> 보관 위치. 위에서부터 먼저 맞는 규칙이 적용된다.
  # relative_path가 '/'로 끝나므로 바꿔 넣는 쪽도 '/'로 끝나야 한다.
  output_root <- case_when(
    str_detect(id, "^(C1|C2|DC|EN|G5|G6|G7|GS|H1|H3|HC|HM|M1|M2|M3|M5|M7|M8|M9|OB|PSMA|PSMA2|PSMA3|TMJ|UR)[BMPVX]") ~ "D:/",
    str_detect(id, "^(AN|CA|CM|EY|G1|G2|G4|G8|G9|MU|N1|NM|NS|NU|O1|OS|P1|PS|PY|RD|RH|SK|TR)[BMPVX]") ~ "E:/",
    TRUE ~ 'C:/Temp/Unsorted/'   # 접두어를 모르거나 ID를 못 뽑은 경우
  )
  
  # fixed(): 경로를 정규식이 아닌 글자 그대로 찾는다.
  str_replace(path, fixed(relative_path), output_root)
}

# segmentation 결과가 모두 있는지 검사하고 seg_db.csv를 갱신한다.
#   full  = 전체 database(gz_all)를 검사해서 seg_db.csv를 새로 만든다.
#   quick = work_dir에 새로 처리된 것만 검사해서 기존 seg_db.csv에 추가한다.
# 전역 변수 사용: gz_all, work_dir, modules, hc_modules, tmj_modules, ent_modules, share_dir, home_dir
update_seg_db <- function(task = c('full', 'quick')) {
  # 인자 없이 부르면 'full', 오타면 에러.
  # (이게 없으면 task가 c('full','quick') 두 개인 채로 switch에 들어가 에러가 난다.)
  task <- match.arg(task)
  
  # 검사 폴더들의 상위 폴더 목록
  src_dir <- switch(
    task,
    full  = gz_all,
    quick = dir_ls(work_dir, type = 'directory')   # 파일이 섞여 있으면 아래 dir_ls가 에러를 내므로 폴더만
  )
  
  # 검사 폴더: 이름이 '<검사ID>_<날짜8자리>' 형식인 것만
  df_subjects <- dir_ls(src_dir, recurse = FALSE, type = "directory", regexp = "_\\d{8}$") |>
    tibble(subjdir = _) |>
    mutate(
      subjid_long = basename(subjdir),                   # 예: HCB2301234567_20230105
      subjid      = str_remove(subjid_long, "_\\d{8}$")  # 예: HCB2301234567
    )
  cat(nrow(df_subjects), "subject folder(s) found\n")
  
  # 검사 종류별로 나눈다. 종류에 따라 있어야 하는 segmentation module이 다르다.
  df_hc    <- df_subjects |> filter(str_detect(subjid, "^HC[BMPVX]"))
  df_tmj   <- df_subjects |> filter(str_detect(subjid, "^TMJ[BMPVX]"))
  df_ent   <- df_subjects |> filter(str_detect(subjid, "^EN[BMPVX]"))
  df_nonhc <- df_subjects |> filter(!str_detect(subjid, "^(HC[BMPVX]|TMJ[BMPVX]|EN[BMPVX])"))
  
  # 네 그룹이 겹치거나 빠짐 없이 전체를 덮는지 확인
  stopifnot(nrow(df_hc) + nrow(df_tmj) + nrow(df_ent) + nrow(df_nonhc) == nrow(df_subjects))
  
  # 그룹별로 있어야 하는 module 목록 (CT, SUV는 공통)
  module_map <- list(
    list(data = df_tmj,   modules = c("CT", "SUV", tmj_modules)),
    list(data = df_ent,   modules = c("CT", "SUV", ent_modules)),
    list(data = df_hc,    modules = c("CT", "SUV", hc_modules)),
    list(data = df_nonhc, modules = c("CT", "SUV", modules))
  )
  
  # 검사 x module 조합마다 있어야 할 파일 경로를 만든다: <검사폴더>/<module>_<검사ID>.nii.gz
  y <- map(module_map, \(x) crossing(x$data, module = x$modules)) |>
    bind_rows() |>
    mutate(segfile = file.path(subjdir, paste0(module, "_", subjid, ".nii.gz")))
  
  # 하나라도 없으면 어떤 파일이 없는지 전부 보여주고 중단
  cat("Checking missing segmentation files..\n")
  missing <- y |> filter(!file.exists(segfile))
  if (nrow(missing) > 0) {
    print(missing$segfile)   # tibble은 10행만 보여주므로 경로 전체를 출력
    stop(nrow(missing), " segmentation file(s) missing")
  }
  
  # 크기가 0인 파일(쓰다가 실패한 파일)이 있으면 중단
  cat("Checking 0-byte files..\n")
  zero_files <- y |> filter(file_size(segfile) == 0)
  if (nrow(zero_files) > 0) {
    print(zero_files$segfile)
    stop(nrow(zero_files), " segmentation file(s) are zero-files")
  }
  
  # 여기까지 왔으면 모든 검사가 통과. 검사당 한 행으로 정리.
  df <- df_subjects |>
    mutate(
      accn  = str_extract(subjid, "\\d{10,13}"),             # accession 번호 (문자)
      pdate = str_extract(subjid_long, "\\d{8}$") |> ymd(),  # 검사 날짜
      qdate = Sys.Date()                                     # seg_db에 등록한 날짜
    ) |>
    select(accn, pdate, subjid, subjid_long, subjdir, qdate) |>
    arrange(desc(pdate))
  
  if (task == 'quick') {
    # work_dir 경로를 보관 드라이브 경로로 바꿔서 기록
    df$subjdir <- temp_to_arx(df$subjdir)
    
    # accn을 문자로 읽는다. 그냥 읽으면 숫자가 되어 bind_rows가 형식 불일치로 에러를 낸다.
    past_df <- read_csv(path(share_dir, 'seg_db.csv'), show_col_types = FALSE,
                        col_types = cols(accn = col_character()))
    
    # 새 행을 위에 붙이고, 같은 검사가 이미 있으면 새 행만 남긴다 (distinct는 처음 나온 행을 유지).
    final_df <- bind_rows(df, past_df) |>
      distinct(subjid_long, .keep_all = TRUE)
  } else {
    final_df <- df
  }
  
  write_csv(final_df, path(share_dir, "seg_db.csv"))
  write_csv(final_df, path(home_dir, "seg_db.csv"))
  
  return(final_df)   # 이번에 검사한 것만 돌려준다 (전체 DB는 final_df)
}
