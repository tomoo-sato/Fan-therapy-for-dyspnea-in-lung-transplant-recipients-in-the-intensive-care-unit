# ==============================================================================
# FANTASTIC study ブラインド統計解析スクリプト（単一ファイル完結版）
#
# 準拠文書: 研究計画書「集中治療室における肺移植患者の呼吸困難に対する送風療法の
#           有効性の検証：多施設クロスオーバー無作為比較試験（FANTASTIC study）」
#           Ver 2.6（jRCT1020240040）
# R実行環境のバージョンは末尾sessionInfo()により記録する。
# 解析集団: 初期設定ITT／mITTは明示選択式（研究計画書・SAPの承認が必要）
# 盲検状態: 介入ラベルは Trt_A / Trt_B。顔／足の対応づけは盲検解除後に行う。
# ==============================================================================

library(readxl)
library(nlme)
library(emmeans)

# 多重補完感度分析（計画書第7章）用。欠測率が5%未満なら未使用。
has_mice <- requireNamespace("mice", quietly = TRUE)

# 多重補完の計算仕様案（計画書は回数・方法を明記していない）。
# 以下は盲検解除前に統計解析責任者（福島県立医科大学 臨床研究イノベーションセンター）
# の承認を受けて確定し、メモランダム（計画書第28章(3)）として記録すること。
# 承認前にこの値を変更してはならず、盲検解除後の変更は行わない。
MI_APPROVED_BY   <- ""  # 承認者名（承認後に記入）
MI_APPROVED_DATE <- ""  # 承認日 YYYY-MM-DD（承認後に記入）
MI_M      <- 30        # 補完数
MI_MAXIT  <- 20        # 反復回数
MI_METHOD <- "pmm"     # predictive mean matching（連続・順序尺度に頑健）
MI_SEED   <- 20250206  # 乱数seed

# 解析集団の選択。添付された計画書はITTであり、初期値は維持する。
# mITT使用時はSAP上の定義・変更日・承認者を別途記録すること。
# "mITT" = 無作為化され、少なくとも1期の介入が実施された患者。
# mITTでは実施記録（Intervention_performed1/2等）の明示列が必須。
ANALYSIS_SET <- "ITT"  # "ITT" または "mITT"
if (!(ANALYSIS_SET %in% c("ITT", "mITT"))) stop("ANALYSIS_SETはITTかmITTのみです。")

# ------------------------------------------------------------------------------
# 0. 出力・統計解析の補助関数
# ------------------------------------------------------------------------------

# 計画書第7章の記述統計: 平均・標準偏差・中央値・四分位範囲・最小値・最大値
fmt_cont <- function(x) {
  x_clean <- x[!is.na(x)]
  n <- length(x_clean)
  n_miss <- sum(is.na(x))
  if (n == 0) return(sprintf("n=0 (欠測%d)", n_miss))
  sprintf("n=%d (欠測%d) | %.2f ± %.2f | %.2f [%.2f, %.2f] | %.2f–%.2f",
          n, n_miss, mean(x_clean), sd(x_clean), median(x_clean),
          quantile(x_clean, 0.25, type = 7), quantile(x_clean, 0.75, type = 7),
          min(x_clean), max(x_clean))
}

# 計画書第7章の線形混合効果モデル（ランダム効果：個人）
fit_lmm <- function(fixed_formula, dataset, analysis_label, quiet = FALSE) {
  needed <- unique(c(all.vars(fixed_formula), "patient_id"))
  complete <- stats::complete.cases(dataset[, needed, drop = FALSE])
  d <- droplevels(dataset[complete, , drop = FALSE])
  if (!quiet) {
    cat(sprintf("\n[%s] 登録対象=%d行、解析対象=%d行、対象者=%d名\n",
                analysis_label, nrow(dataset), nrow(d),
                length(unique(d$patient_id))))
  }
  if (nrow(d) == 0L) stop(analysis_label, ": 解析可能な観測値がありません。")
  model <- tryCatch(
    nlme::lme(fixed = fixed_formula,
              random = ~ 1 | patient_id,
              data = d, method = "REML", na.action = stats::na.fail,
              control = nlme::lmeControl(msMaxIter = 200, niterEM = 50)),
    error = function(e) {
      stop(analysis_label, " のLMMは推定できません: ", conditionMessage(e),
           "\n対象数、各水準の症例数、説明変数の線形従属性を確認してください。",
           call. = FALSE)
    }
  )
  list(fit = model, data = d)
}

# 計画書第7章: 有意水準は両側5%、95%信頼区間を算出する。
show_fixed_effects <- function(model, alpha = 0.05) {
  tt <- as.data.frame(summary(model)$tTable)
  tt$Term <- rownames(tt)
  tt$CI_lower <- tt$Value - stats::qt(1 - alpha / 2, tt$DF) * tt$Std.Error
  tt$CI_upper <- tt$Value + stats::qt(1 - alpha / 2, tt$DF) * tt$Std.Error
  names(tt)[names(tt) == "Value"] <- "Estimate"
  names(tt)[names(tt) == "Std.Error"] <- "SE"
  names(tt)[names(tt) == "t-value"] <- "t"
  names(tt)[names(tt) == "p-value"] <- "p"
  tt <- tt[, c("Term", "Estimate", "SE", "DF", "t", "p", "CI_lower", "CI_upper")]
  cat(sprintf("固定効果推定（両側検定、%g%%信頼区間）\n", 100 * (1 - alpha)))
  print(tt, row.names = FALSE, digits = 4)
  invisible(tt)
}

# 計画書第7章: 持ち越し効果は治療の順序を固定効果としてLMMで評価し、
# 検出力が低いため有意水準を10%とする。
show_carryover_test <- function(model) {
  alpha_carryover <- 0.10
  tt <- summary(model)$tTable
  term <- "seq_fSeq1"
  if (!(term %in% rownames(tt))) {
    stop("順序（持ち越し効果）の係数が推定できません。割付とモデルを確認してください。")
  }
  est <- tt[term, "Value"]; se <- tt[term, "Std.Error"]
  d_f <- tt[term, "DF"];    p  <- tt[term, "p-value"]
  ci <- est + c(-1, 1) * stats::qt(1 - alpha_carryover / 2, d_f) * se
  cat("\n順序効果（持ち越し効果の代理評価: Seq1 - Seq0）\n")
  cat(sprintf("  計画書第7章の事前規定有意水準: 両側10%% (alpha=%.2f)\n", alpha_carryover))
  cat(sprintf("  Estimate=%.4f, SE=%.4f, df=%.1f, p=%.4f, 90%%CI=[%.4f, %.4f]\n",
              est, se, d_f, p, ci[1], ci[2]))
  decision <- if (!is.finite(p)) "判定不能（p値を確認）" else
    if (p < alpha_carryover) "順序効果が有意（p < 0.10）" else
      "順序効果の有意差を検出せず（p >= 0.10）"
  cat("  判定: ", decision, "\n", sep = "")
  cat("  注: この順序係数だけで純粋な持ち越し効果の有無は断定できません。\n")
  invisible(c(estimate = est, se = se, df = d_f, p = p))
}

# 計画書第7章: 「Period 1 で送風療法を受けた群の変化量を、同じ Period 1 でプラセボを
# 受けた群の変化量と比較し、同様に Period 2 での送風療法群とプラセボ群を比較する」。
# 2x2クロスオーバーでは trt*period 交互作用と順序効果が同一情報のため、
# 期間別推定のモデルには順序の固定効果を重複して入れない（階数不足の回避）。
# 全体の治療効果は主解析モデル（交互作用なし）で推定し、本関数は期間別の比較のみに用いる。
# v2.9: v2.8の交互作用なし期間別表示（両期が同値となる）から、v2.7の交互作用モデルに戻した。
period_lmm <- function(outcome_var, dataset, label) {
  form <- stats::as.formula(paste(outcome_var,
                                  "~ trt_f * period_f + age + sex_f + sofa"))
  cat("\n", strrep("-", 65), "\n", label,
      ": 期間別の治療効果（治療×期間交互作用モデル）\n", sep = "")
  fitted <- fit_lmm(form, dataset, paste0(label, "（期間別）"))
  # lme の data はローカル変数のため、emmeans に明示的に渡す。
  emm <- emmeans::emmeans(fitted$fit, specs = ~ trt_f | period_f,
                          data = fitted$data)
  period_diff <- emmeans::contrast(
    emm, method = list("Trt_B_minus_Trt_A" = c(-1, 1)), by = "period_f")
  # 計画書に多重比較調整の規定はないため調整を行わない。
  cat("各期間の Trt_B - Trt_A（両側5%、95%信頼区間、多重比較調整なし）:\n")
  print(summary(period_diff, infer = c(TRUE, TRUE), level = 0.95,
                adjust = "none"), digits = 4)

  # 計画書第7章のピリオド効果の記述:「送風療法を受けた群における Period 1 での
  # 平均変化量と Period 2 での平均変化量を比較し」に対応する介入別の期間比較。
  # 主要解析モデルの period_f2（両介入で共通と仮定した全体のピリオド効果）とは
  # 別の推定量であり、同一の交互作用モデルから得られる対比である。
  emm_p <- emmeans::emmeans(fitted$fit, specs = ~ period_f | trt_f,
                            data = fitted$data)
  trt_period_diff <- emmeans::contrast(
    emm_p, method = list("Period2_minus_Period1" = c(-1, 1)), by = "trt_f")
  cat("\n介入別の Period 2 - Period 1（両側5%、95%信頼区間、多重比較調整なし）:\n")
  print(summary(trt_period_diff, infer = c(TRUE, TRUE), level = 0.95,
                adjust = "none"), digits = 4)
  invisible(list(model = fitted$fit, contrasts = period_diff,
                 period_by_trt = trt_period_diff))
}

# ------------------------------------------------------------------------------
# 1. データ読み込み・整合性確認
# ------------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
path_candidates <- c(if (length(args) > 0L) args[1],
                     Sys.getenv("FANTASTIC_DATA", unset = NA_character_),
                     "データ固定Ver.4 割り付けBlind.xlsx")
path_candidates <- path_candidates[!is.na(path_candidates)]
found <- path_candidates[file.exists(path_candidates)]
if (length(found) == 0L) {
  stop("入力Excelが見つかりません。\n",
       "  Rscript FANTASTIC_blind_analysis_protocol_v2.6.R 'Excelファイルのパス'\n",
       "として実行するか、Excelを作業ディレクトリに置いてください。")
}
data_path <- found[1]
cat("入力データ: ", data_path, "\n", sep = "")
df <- as.data.frame(readxl::read_excel(data_path,
                                       sheet = "データドッキング固定", na = "NA"))

# 列番号ベースのリネームは行わない（列入替時の誤改名防止）。
required_columns <- c("No", "Hospital", "Sequence", "Age", "Female",
                      "SOFA score", "Ventilator")
for (per in 1:2) {
  required_columns <- c(required_columns,
    paste0(c("Dyspnea-NRS", "IC-RDOS", "P0.1", "Anxiety-NRS",
             "Respiratory_rate", "SpO2", "Systolic_blood_pressure",
             "Diastolic_blood_pressure", "Heart_Rate", "Face_temperature"), "_pre", per),
    paste0(c("Dyspnea-NRS", "IC-RDOS", "P0.1", "Anxiety-NRS",
             "Respiratory_rate", "SpO2", "Systolic_blood_pressure",
             "Diastolic_blood_pressure", "Heart_Rate", "Face_temperature",
             "Airflow_discomfort_NRS", "Adverse_event"), "_post", per))
}
missing_columns <- setdiff(unique(required_columns), names(df))
if (length(missing_columns)) {
  stop("必要な列が見つかりません: ", paste(missing_columns, collapse = ", "))
}

# 因子型・文字型による0/1比較の揺れを防止する。
df$Sequence <- suppressWarnings(as.integer(as.character(df$Sequence)))
if (anyNA(df$Sequence) || !all(df$Sequence %in% c(0L, 1L))) {
  stop("Sequenceには欠測のない0/1が必要です。")
}
if (anyNA(df$No) || anyNA(df$Hospital)) {
  stop("NoまたはHospitalに欠測があります。患者IDを確認してください。")
}
df$patient_key <- paste(as.character(df$Hospital), as.character(df$No), sep = "::")
if (anyDuplicated(df$patient_key)) {
  stop("同一施設内で患者IDが重複しています。HospitalとNoを確認してください。")
}

# 縦持ち: 1行=患者×期。盲検下の割付規則:
#   Sequence0: Period1=Trt_A, Period2=Trt_B
#   Sequence1: Period1=Trt_B, Period2=Trt_A
make_period_df <- function(per) {
  pre <- paste0("_pre", per); post <- paste0("_post", per)
  out <- data.frame(
    patient_id = df$patient_key,
    seq = df$Sequence,
    period = per,
    trt = ifelse((df$Sequence == 0 & per == 1) |
                 (df$Sequence == 1 & per == 2), "Trt_A", "Trt_B"),
    age = df$Age,
    sex = df$Female,
    sofa = df[["SOFA score"]],
    vent = df$Ventilator,
    hosp = df$Hospital,
    nrs_t0 = df[[paste0("Dyspnea-NRS", pre)]],
    nrs_t5 = df[[paste0("Dyspnea-NRS", post)]],
    icrdos_t0 = df[[paste0("IC-RDOS", pre)]],
    icrdos_t5 = df[[paste0("IC-RDOS", post)]],
    p01_t0 = df[[paste0("P0.1", pre)]],
    p01_t5 = df[[paste0("P0.1", post)]],
    anx_t0 = df[[paste0("Anxiety-NRS", pre)]],
    anx_t5 = df[[paste0("Anxiety-NRS", post)]],
    rr_t0 = df[[paste0("Respiratory_rate", pre)]],
    rr_t5 = df[[paste0("Respiratory_rate", post)]],
    spo2_t0 = df[[paste0("SpO2", pre)]],
    spo2_t5 = df[[paste0("SpO2", post)]],
    sbp_t0 = df[[paste0("Systolic_blood_pressure", pre)]],
    sbp_t5 = df[[paste0("Systolic_blood_pressure", post)]],
    dbp_t0 = df[[paste0("Diastolic_blood_pressure", pre)]],
    dbp_t5 = df[[paste0("Diastolic_blood_pressure", post)]],
    hr_t0 = df[[paste0("Heart_Rate", pre)]],
    hr_t5 = df[[paste0("Heart_Rate", post)]],
    ftemp_t0 = df[[paste0("Face_temperature", pre)]],
    ftemp_t5 = df[[paste0("Face_temperature", post)]],
    discomfort_t5 = df[[paste0("Airflow_discomfort_NRS", post)]],
    ae_t5 = df[[paste0("Adverse_event", post)]],
    stringsAsFactors = FALSE
  )
  for (x in c("NRS", "ICRDOS", "P01", "ANX", "RR", "SpO2", "SBP", "DBP", "HR", "Ftemp")) {
    field <- switch(x, NRS = "nrs", ICRDOS = "icrdos", P01 = "p01",
                    ANX = "anx", RR = "rr", SpO2 = "spo2", SBP = "sbp",
                    DBP = "dbp", HR = "hr", Ftemp = "ftemp")
    out[[paste0("d", x)]] <- out[[paste0(field, "_t5")]] - out[[paste0(field, "_t0")]]
  }
  out
}

dat <- rbind(make_period_df(1), make_period_df(2))
dat$patient_id <- factor(dat$patient_id)
dat$seq_f <- factor(dat$seq, levels = c(0, 1), labels = c("Seq0", "Seq1"))
dat$period_f <- factor(dat$period, levels = c(1, 2))
dat$trt_f <- factor(dat$trt, levels = c("Trt_A", "Trt_B"))
dat$sex_f <- factor(dat$sex, levels = c(0, 1))
if (anyNA(dat$sex_f)) warning("Femaleに0/1以外または欠測が含まれています。")
stopifnot(!anyDuplicated(dat[c("patient_id", "period_f")]))
stopifnot(all(
  (dat$seq_f == "Seq0" & dat$period_f == "1" & dat$trt_f == "Trt_A") |
  (dat$seq_f == "Seq0" & dat$period_f == "2" & dat$trt_f == "Trt_B") |
  (dat$seq_f == "Seq1" & dat$period_f == "1" & dat$trt_f == "Trt_B") |
  (dat$seq_f == "Seq1" & dat$period_f == "2" & dat$trt_f == "Trt_A")
))

dat_rand <- dat   # 無作為化された全患者×期（CONSORTフロー用に保持）

cat("\n無作為化患者: ", nrow(df), "名\n", sep = "")
cat("順序群別人数:\n"); print(table(df$Sequence))

# ------------------------------------------------------------------------------
# 1b. 解析集団の定義（ITT / mITT選択式）
# ------------------------------------------------------------------------------
# 計画書第7章の規定どおり intention-to-treat 方式で解析する。
# 無作為化された全患者を、割り付けられた順序に従って解析対象とする。
#
# 除外について: 測定値がすべて欠測という理由だけでITT患者を自動除外しない。
# 明示的に入力された無作為化エラー患者のみ除外候補とし、原票・無作為化記録で
# 除外理由の妥当性を確認する。通常の欠測や未介入はITTに保持。
# mITTの定義（1期以上の実施）はITTの代わりとなるためSAP改訂が必要。
#
# 除外しないもの:
#   無作為化後に呼吸困難NRSが3未満となり、介入開始基準（第5.2章(2)1)(1)）を
#   満たさず介入を実施しなかった症例は、計画書遵守の対応であり逸脱ではないため、
#   ITT集団に含める。これらの症例の主要アウトカムは欠測として扱い、
#   欠測率の分母に含め、多重補完感度分析の対象とする。

# 除外症例の指定（患者ID "Hospital::No" 形式）。
#
# 本試験の運用（研究代表者確認済み）:
#   割り付け誤入力により無作為化され介入が行われなかった症例は、
#   データ固定（データ固定Ver.4）の時点で既に除外されている。
#   したがって入力データには当該症例が含まれておらず、本定数は空のままとする。
#   スクリプト内での追加除外は行われない（自動検出も0名となる）。
#
# 注意: CONSORTフロー図の「無作為化」人数は、本データの行数ではなく
#   UMIN INDICE cloud の症例登録記録に基づく無作為化総数を記載し、
#   データ固定時に除外した症例数と理由を併記すること。
#
# 明確な無作為化の事務的エラーが原記録で確認された患者に限り指定する。
# 空なら誰も除外しない。測定値が全欠測の症例は警告してITTに残す。
EXCLUDE_RANDOMIZATION_ERROR <- character(0)

# 介入実施の有無（CONSORTフロー用。mITT選択時のみ対象選定にも使用）。
# 明示列があればそれを用い、なければ当該期の介入後測定値が
# 全項目欠測であることをもって介入未実施とみなす。
post_items <- c("Dyspnea-NRS", "IC-RDOS", "P0.1", "Anxiety-NRS", "Respiratory_rate",
                "SpO2", "Systolic_blood_pressure", "Diastolic_blood_pressure",
                "Heart_Rate", "Face_temperature", "Airflow_discomfort_NRS")
intervened_flag <- function(per) {
  cand <- c(paste0("Intervention_performed", per),
            paste0("Intervention_performed_post", per))
  hit <- cand[cand %in% names(df)]
  if (length(hit)) {
    v <- suppressWarnings(as.integer(as.character(df[[hit[1]]])))
    if (anyNA(v) || !all(v %in% c(0L, 1L))) {
      stop(hit[1], " には欠測のない0/1が必要です。")
    }
    attr(v, "source") <- hit[1]
    return(v)
  }
  cols <- paste0(post_items, "_post", per)
  cols <- cols[cols %in% names(df)]
  v <- as.integer(rowSums(!is.na(df[, cols, drop = FALSE])) > 0L)
  attr(v, "source") <- "導出（介入後測定値の有無）"
  v
}
iv1 <- intervened_flag(1); iv2 <- intervened_flag(2)
cat("介入実施の判定根拠: 第1期=", attr(iv1, "source"),
    " / 第2期=", attr(iv2, "source"), "\n", sep = "")

dat_rand$intervened <- c(iv1, iv2)
df$n_intervened_p1 <- as.integer(iv1)
df$n_intervened_p2 <- as.integer(iv2)
df$n_intervened <- df$n_intervened_p1 + df$n_intervened_p2
# 無作為化後の測定値が一切存在しない症例（pre/post、両期すべて欠測）
meas_cols <- unlist(lapply(1:2, function(p)
  c(paste0(post_items, "_pre", p), paste0(post_items, "_post", p))))
meas_cols <- meas_cols[meas_cols %in% names(df)]
no_postrand_data <- rowSums(!is.na(df[, meas_cols, drop = FALSE])) == 0L

if (length(EXCLUDE_RANDOMIZATION_ERROR)) {
  unknown <- setdiff(EXCLUDE_RANDOMIZATION_ERROR, df$patient_key)
  if (length(unknown)) stop("除外指定された患者IDが見つかりません: ", paste(unknown, collapse=", "))
}
excl_flag <- df$patient_key %in% EXCLUDE_RANDOMIZATION_ERROR
if (any(no_postrand_data & !excl_flag)) {
  warning("無作為化後の測定値がすべて欠測の患者が ",
          sum(no_postrand_data & !excl_flag), "名います。自動除外せず記録を確認してください。")
}

if (ANALYSIS_SET == "mITT") {
  # 測定値だけでは介入未実施と測定漏れを区別できないため明示記録が必要。
  if (identical(attr(iv1, "source"), "導出（介入後測定値の有無）") ||
      identical(attr(iv2, "source"), "導出（介入後測定値の有無）")) {
    stop("mITT指定時は介入実施の明示列（Intervention_performed1/2など）が必須です。",
         "測定値の有無による推定だけでmITT対象を決めないでください。")
  }
  eligible_population <- (iv1 == 1L | iv2 == 1L)
  cat("mITT定義：無作為化され、少なくとも1期に介入実施記録がある患者。\n")
} else {
  eligible_population <- rep(TRUE, nrow(df))
}
analysis_ids <- df$patient_key[!excl_flag & eligible_population]
cat("\n--- 解析集団フロー（CONSORT）---\n")
cat(sprintf("入力データ患者数: %d名（元の無作為化総数とは限らない）\n", nrow(df)))
cat(sprintf("原記録で確認した無作為化エラーの明示除外: %d名\n", sum(excl_flag)))
cat(sprintf("解析集団方式: %s / 解析集団: %d名\n", ANALYSIS_SET, length(analysis_ids)))
if (ANALYSIS_SET == "mITT") {
  cat(sprintf("mITT定義に基づく未介入者の除外: %d名\n",
              sum(!eligible_population & !excl_flag)))
}
cat("注：CONSORTの無作為化総数・除外理由はUMIN等の原記録から確認してください。\n")

# 使用するデータは、割付順序を保持した患者×期（両期）のデータ。
dat <- droplevels(subset(dat_rand, patient_id %in% analysis_ids))
df_itt <- df[df$patient_key %in% analysis_ids, , drop = FALSE]  # 互換性維持の変数名
if (nrow(dat) == 0L) stop("解析集団に該当する観測がありません。")
cat(sprintf("%s解析対象: %d名・%d患者×期観測\n",
            ANALYSIS_SET, length(analysis_ids), nrow(dat)))
cat("期・介入別行数:\n"); print(table(dat$period_f, dat$trt_f))
cat("介入実施状況（解析集団）：\n")
n_iv <- df_itt$n_intervened_p1 + df_itt$n_intervened_p2
print(table(介入実施期数 = n_iv, Sequence = df_itt$Sequence))
if (any(n_iv == 0L)) {
  nrs1_zero <- df_itt[["Dyspnea-NRS_pre1"]][n_iv == 0L]
  cat(sprintf("介入なしのうち介入前NRS<3の患者: %d名\n",
              sum(!is.na(nrs1_zero) & nrs1_zero < 3)))
  cat("未介入の理由・欠測メカニズムは原票で確認してください。\n")
}

# 適格基準（第3.1章）・介入開始基準（第5.2章）のモニタリング。
# 以下の出力によって解析対象を変更することはない。
cat("\n--- 適格性モニタリング（この出力による追加除外は行わない）---\n")
nonmissing_baseline <- !is.na(dat$nrs_t0)
cat(sprintf("介入直前の呼吸困難NRSが3未満の観測: %d / %d\n",
            sum(nonmissing_baseline & dat$nrs_t0 < 3), sum(nonmissing_baseline)))
if ("Days_post-transplantation" %in% names(df_itt)) {
  days <- suppressWarnings(as.numeric(df_itt[["Days_post-transplantation"]]))
  cat(sprintf("解析集団で術後5〜14日の範囲外: %d名\n",
              sum(!is.na(days) & (days < 5 | days > 14))))
}
# データ仕様（確認済み）: SOFA score と Ventilator は患者単位で1回のみ記録され、
# 第1期・第2期で同一の値を用いる。計画書第7章の「送風時のSOFAスコア」は
# 介入日の患者単位の値として運用されている。
# 統計学的含意: 両変数は被験者内で定数のため、ランダム切片モデルにおいて
# 被験者間の情報のみを提供し、治療効果（被験者内比較）の推定量とは直交する。
# 共変量調整の目的（残差分散の低減）は満たされ、モデル変更は不要。
sofa_const <- all(tapply(dat$sofa, dat$patient_id,
                         function(z) length(unique(z[!is.na(z)])) <= 1L))
vent_const <- all(tapply(dat$vent, dat$patient_id,
                         function(z) length(unique(z[!is.na(z)])) <= 1L))
cat(sprintf("データ仕様: SOFA score・Ventilator は患者単位（両期で同一値）。検証 SOFA=%s, Ventilator=%s\n",
            sofa_const, vent_const))
if (!(sofa_const && vent_const)) {
  stop("SOFA score または Ventilator が期間で異なります。データ仕様の前提と矛盾するため確認してください。")
}
# ウォッシュアウト（計画書第5.1章(4)）: 1時間以上のウォッシュアウトは
# 介入手順⑦⑧（タイマー設定）により運用上管理されており、遵守しているものとして扱う。
# 実時間は調査項目として記録していないため本データからは検証できない。
# 計画書第7章が規定するウォッシュアウト効果の評価（第1期T0 対 第2期T0 の基線値比較、
# 表6）が、ウォッシュアウトの妥当性に関する本試験の検証手段である。
cat("ウォッシュアウト: 1時間以上を運用上管理し遵守したものとして扱う（実時間の記録なし）。\n",
    "               妥当性の検証は表6（順序群別の第1期T0 対 第2期T0）による。\n", sep = "")

# ------------------------------------------------------------------------------
# 2. 表1: ベースライン特性（計画書第7章に列挙された項目に限定）
#     「年齢、性別、BMI、肺移植適応疾患、酸素デバイス、送風時のSOFAスコア、
#       人工呼吸器使用の有無、気管切開の有無、麻薬、鎮静剤の使用状況」
#     連続変数: Wilcoxon順位和検定 / カテゴリー変数: カイ二乗検定（またはFisher正確検定）
# ------------------------------------------------------------------------------
cat("\n", strrep("=", 65), "\n表1: 背景因子（", ANALYSIS_SET,
    "解析集団、Seq0 vs Seq1）\n", sep = "")
cat("解析集団: ", nrow(df_itt), "名（入力患者数 ", nrow(df), "名）\n", sep = "")
b <- df_itt

cat("\n[登録施設（記述のみ、計画書に群間比較の規定なし）]\n")
print(table(Hospital = b$Hospital, Sequence = b$Sequence, useNA = "ifany"))

cont_vars <- c("Age", "Body_Mass_Index", "SOFA score",
               # 計画書第7章「試験中の変数」としての主要・副次アウトカムの基線値
               "Dyspnea-NRS_pre1", "IC-RDOS_pre1", "Anxiety-NRS_pre1", "P0.1_pre1")
for (v in cont_vars) {
  if (!(v %in% names(b))) { warning("表1の列がありません（省略）: ", v); next }
  x0 <- b[[v]][b$Sequence == 0]; x1 <- b[[v]][b$Sequence == 1]
  p <- tryCatch(stats::wilcox.test(x0, x1, exact = FALSE)$p.value,
                error = function(e) NA_real_)
  cat(sprintf("\n[%s]\n 全体: %s\n Seq0: %s\n Seq1: %s\n Wilcoxon順位和 p=%.4f\n",
              v, fmt_cont(b[[v]]), fmt_cont(x0), fmt_cont(x1), p))
}

cat_vars <- c("Female", "Diagnosis", "Oxygen_device_pre1", "Ventilator",
              "Tracheostomy", "Opioids_pre1", "Sedation_pre1")
for (v in cat_vars) {
  if (!(v %in% names(b))) { warning("表1の列がありません（省略）: ", v); next }
  cat("\n[", v, "]\n", sep = "")
  tb <- table(Value = b[[v]], Sequence = b$Sequence, useNA = "ifany")
  print(tb)
  cat("列内割合（%）:\n"); print(round(100 * prop.table(tb, margin = 2), 1))
  tb_test <- table(b[[v]], b$Sequence)
  if (nrow(tb_test) >= 2L && ncol(tb_test) == 2L) {
    chi <- suppressWarnings(stats::chisq.test(tb_test, correct = FALSE))
    if (any(chi$expected < 5)) {
      p <- tryCatch(stats::fisher.test(tb_test)$p.value, error = function(e) NA_real_)
      cat(sprintf("Fisher正確検定 p=%.4f\n", p))
    } else {
      cat(sprintf("カイ二乗検定 p=%.4f\n", chi$p.value))
    }
  }
}

# ------------------------------------------------------------------------------
# 3. 表2: 主要・副次評価項目の記述統計（介入別・期間別）
#     計画書第6章の主要評価項目（呼吸困難NRS）および副次的評価項目
# ------------------------------------------------------------------------------
cat("\n", strrep("=", 65), "\n表2: 主要・副次評価項目の記述統計\n", sep = "")
outcomes <- list(
  list(name = "呼吸困難NRS（主要評価項目）", t0 = "nrs_t0",    t5 = "nrs_t5",    d = "dNRS"),
  list(name = "IC-RDOS",                     t0 = "icrdos_t0", t5 = "icrdos_t5", d = "dICRDOS"),
  list(name = "P0.1",                        t0 = "p01_t0",    t5 = "p01_t5",    d = "dP01"),
  list(name = "不安NRS",                     t0 = "anx_t0",    t5 = "anx_t5",    d = "dANX"),
  list(name = "呼吸回数",                    t0 = "rr_t0",     t5 = "rr_t5",     d = "dRR"),
  list(name = "SpO2",                        t0 = "spo2_t0",   t5 = "spo2_t5",   d = "dSpO2"),
  list(name = "収縮期血圧",                  t0 = "sbp_t0",    t5 = "sbp_t5",    d = "dSBP"),
  list(name = "拡張期血圧",                  t0 = "dbp_t0",    t5 = "dbp_t5",    d = "dDBP"),
  list(name = "脈拍数",                      t0 = "hr_t0",     t5 = "hr_t5",     d = "dHR"),
  list(name = "顔面皮膚温度",                t0 = "ftemp_t0",  t5 = "ftemp_t5",  d = "dFtemp")
)
for (o in outcomes) {
  cat("\n*** ", o$name, " ***\n", sep = "")
  ds <- if (o$d == "dP01") subset(dat, vent == 1L) else dat
  for (tr in levels(dat$trt_f)) {
    z <- ds[ds$trt == tr, , drop = FALSE]
    cat(sprintf("全期間 %s: T0 %s | T5 %s | 変化量 %s\n",
                tr, fmt_cont(z[[o$t0]]), fmt_cont(z[[o$t5]]), fmt_cont(z[[o$d]])))
  }
  for (per in 1:2) for (tr in levels(dat$trt_f)) {
    z <- ds[ds$period == per & ds$trt == tr, , drop = FALSE]
    cat(sprintf("期%d %s: T0 %s | T5 %s | 変化量 %s\n",
                per, tr, fmt_cont(z[[o$t0]]), fmt_cont(z[[o$t5]]), fmt_cont(z[[o$d]])))
  }
}
cat(sprintf("\n参考: P0.1解析対象は人工呼吸器使用例（vent=1）。%d名 / %d名\n",
            sum(df_itt$Ventilator == 1, na.rm = TRUE), nrow(df_itt)))
if (any(!is.na(dat$dP01) & (is.na(dat$vent) | dat$vent != 1L))) {
  warning("人工呼吸器使用例以外にP0.1変化量の実測値があります。元データ・vent符号を確認してください。")
}

cat("\n送風の不快感NRS（副次評価項目、T5のみ測定、介入別）:\n")
for (tr in levels(dat$trt_f)) {
  cat(tr, ": ", fmt_cont(dat$discomfort_t5[dat$trt == tr]), "\n", sep = "")
}

# ------------------------------------------------------------------------------
# 4. 表3: 主要解析（計画書第7章）
#     主要アウトカム = 5分後のベースラインからの呼吸困難NRS変化量
#     線形混合効果モデル、固定効果 = 治療・期間・順序（持ち越し）＋年齢・性別・SOFA
#     ランダム効果 = 個人、有意水準 両側5%、95%信頼区間
# ------------------------------------------------------------------------------
cat("\n", strrep("=", 65), "\n表3: 主要解析（調整済み線形混合効果モデル）\n", sep = "")
cat("  dNRS ~ trt_f + period_f + seq_f + age + sex_f + sofa\n")
cat("  ランダム効果: 患者（個人）、REML推定、両側5%\n")
main <- fit_lmm(dNRS ~ trt_f + period_f + seq_f + age + sex_f + sofa,
                dat, "主要解析")
main_fixed <- show_fixed_effects(main$fit)
cat("\n全体の治療効果 = trt_fTrt_B（Trt_B - Trt_A）。\n")
cat("ピリオド効果 = period_f2（Period 2 - Period 1）。\n")
show_carryover_test(main$fit)

# 計画書第7章: 「Period 1 と Period 2 における送風療法群とプラセボ群を
# それぞれ比較する」ことが規定されているため、期間別の治療効果も推定する。
cat("\n", strrep("=", 65), "\n表4: 主要アウトカムの期間別治療効果（計画書第7章）\n", sep = "")
period_main <- period_lmm("dNRS", dat, "呼吸困難NRS")

# ------------------------------------------------------------------------------
# 5. 表5: 副次解析（計画書第7章）
#     IC-RDOS、P0.1、不安NRS を主要解析と同様のLMMで、全体および期間別に解析
# ------------------------------------------------------------------------------
cat("\n", strrep("=", 65), "\n表5: 副次評価項目の調整済みLMM\n", sep = "")
cat("計画書第7章が副次解析の対象として規定するのは IC-RDOS、P0.1、不安NRS。\n")
cat("呼吸回数・SpO2・血圧・顔面皮膚温度・送風の不快感NRSは、計画書第6.2章の\n",
    "副次的評価項目であるが第7章に解析モデルの規定がない。事前規定の解析としては\n",
    "表2の記述統計にとどめる。これらのLMMは第9節（事後の探索的解析）で別途示す。\n", sep = "")
secondary <- list(
  list(name = "IC-RDOS", y = "dICRDOS"),
  list(name = "P0.1",    y = "dP01"),
  list(name = "不安NRS", y = "dANX")
)
for (o in secondary) {
  cat("\n*** ", o$name, " ***\n", sep = "")
  ff <- stats::as.formula(paste(o$y, "~ trt_f + period_f + seq_f + age + sex_f + sofa"))
  tryCatch({
    subdat <- if (o$y == "dP01") subset(dat, vent == 1L) else dat
    obj <- fit_lmm(ff, subdat, o$name)
    # 計画書第7章が副次解析に規定するのは治療効果の推定。順序（持ち越し）の係数は
    # 同一モデルの固定効果として上表に含まれるが、10%判定は主要解析にのみ適用する。
    show_fixed_effects(obj$fit)
  }, error = function(e) cat("解析不能（要確認）: ", conditionMessage(e), "\n", sep = ""))
  tryCatch(period_lmm(o$y, if (o$y == "dP01") subset(dat, vent == 1L) else dat,
                      o$name),
           error = function(e) cat("期間別解析不能（要確認）: ",
                                   conditionMessage(e), "\n", sep = ""))
}

# ------------------------------------------------------------------------------
# 6. 表6: ウォッシュアウト効果（計画書第7章）
#     各順序群において、Period 1 の基線値と Period 2 開始時点の基線値を比較する。
#     正規分布する場合は対応のあるt検定、非正規分布の場合はWilcoxon符号順位検定。
# ------------------------------------------------------------------------------
cat("\n", strrep("=", 65), "\n表6: ウォッシュアウト効果（順序群別、第1期T0 対 第2期T0）\n", sep = "")
cat("計画書は正規性の判定方法を規定していないため、対応t検定の前提である\n",
    "対応差の分布に対するShapiro-Wilk検定（両側5%）で判定する。\n", sep = "")
for (sq in c(0L, 1L)) {
  d <- subset(df_itt, Sequence == sq &
                !is.na(`Dyspnea-NRS_pre1`) & !is.na(`Dyspnea-NRS_pre2`))
  diff_t0 <- d$`Dyspnea-NRS_pre2` - d$`Dyspnea-NRS_pre1`
  cat("\nSequence ", sq, " (n=", length(diff_t0), ")\n", sep = "")
  cat("P2_T0 - P1_T0: ", fmt_cont(diff_t0), "\n", sep = "")
  if (length(diff_t0) < 2L) { cat("評価不可: ペア数が不足しています。\n"); next }
  shapiro_p <- if (length(diff_t0) >= 3L && length(unique(diff_t0)) >= 2L) {
    tryCatch(stats::shapiro.test(diff_t0)$p.value, error = function(e) NA_real_)
  } else NA_real_
  if (!is.na(shapiro_p) && shapiro_p >= 0.05) {
    cat(sprintf("対応差のShapiro-Wilk p=%.4f: 対応のあるt検定を使用\n", shapiro_p))
    ans <- tryCatch(stats::t.test(d$`Dyspnea-NRS_pre2`, d$`Dyspnea-NRS_pre1`,
                                  paired = TRUE), error = function(e) e)
  } else {
    cat(sprintf("対応差のShapiro-Wilk p=%s: Wilcoxon符号順位検定を使用\n",
                ifelse(is.na(shapiro_p), "判定不能", sprintf("%.4f", shapiro_p))))
    ans <- tryCatch(stats::wilcox.test(d$`Dyspnea-NRS_pre2`, d$`Dyspnea-NRS_pre1`,
                                       paired = TRUE, exact = FALSE),
                    error = function(e) e)
  }
  if (inherits(ans, "error")) cat("検定不能: ", conditionMessage(ans), "\n", sep = "") else print(ans)
}

# ------------------------------------------------------------------------------
# 7. 表7: 有害事象・送風の不快感（記述統計）
# ------------------------------------------------------------------------------
cat("\n", strrep("=", 65), "\n表7: 有害事象\n", sep = "")
print(table(Treatment = dat$trt, Period = dat$period,
            AE_Code = dat$ae_t5, useNA = "ifany"))
cat("有害事象コードが0以外の観測（コードの意味は原票で確認）:\n")
print(subset(dat, !is.na(ae_t5) & ae_t5 != 0,
             select = c(patient_id, seq, period, trt,
                        ae_t5, discomfort_t5, nrs_t0, nrs_t5)))

# ------------------------------------------------------------------------------
# 8. 感度分析: 多重補完法（計画書第7章）
#     「主要アウトカムについて5％以上の欠損データが見つかった場合は、
#       多重補完法を用いた感度分析を実施する」
#     欠測率の分母: 登録された全患者の患者×期間観測数（2期）
# ------------------------------------------------------------------------------
cat("\n", strrep("=", 65), "\n主要アウトカム dNRS の欠測状況\n", sep = "")
# 分母: 指定された解析集団の全患者×期（2期）。介入未実施の期についても
# 欠測として分母・分子に含める。mITT時は事前合意した解析対象集団内で計算。
missing_nrs <- sum(is.na(dat$dNRS))
missing_nrs_rate <- missing_nrs / nrow(dat)
run_primary_mi <- missing_nrs_rate >= 0.05
cat(sprintf("  分母（%s解析集団の患者×期）: %d\n", ANALYSIS_SET, nrow(dat)))
cat(sprintf("  参考: うち介入が実施されなかった期 %d\n",
            sum(dat$intervened == 0L)))
cat(sprintf("  欠測: %d / %d (%.2f%%)\n",
            missing_nrs, nrow(dat), 100 * missing_nrs_rate))
cat("  計画書第7章の閾値: 5%以上で多重補完法による感度分析を実施\n")

# Rubinの規則による統合（Barnard-Rubinの自由度調整）
pool_rubin <- function(est_mat, se_mat, dfcom) {
  m <- nrow(est_mat)
  qbar <- colMeans(est_mat)
  ubar <- colMeans(se_mat^2)
  b <- apply(est_mat, 2, stats::var)
  tvar <- ubar + (1 + 1 / m) * b
  lambda <- ((1 + 1 / m) * b) / tvar
  lambda[!is.finite(lambda)] <- 0
  lambda <- pmin(pmax(lambda, 1e-10), 1 - 1e-10)
  df_old <- (m - 1) / lambda^2
  df_obs <- ((dfcom + 1) / (dfcom + 3)) * dfcom * (1 - lambda)
  df_adj <- (df_old * df_obs) / (df_old + df_obs)
  se <- sqrt(tvar)
  t <- qbar / se
  data.frame(Term = colnames(est_mat), Estimate = qbar, SE = se, DF = df_adj,
             t = t, p = 2 * stats::pt(-abs(t), df_adj),
             CI_lower = qbar - stats::qt(0.975, df_adj) * se,
             CI_upper = qbar + stats::qt(0.975, df_adj) * se,
             FMI = (lambda + 2 / (df_adj + 3)) / (lambda + 1),
             row.names = NULL)
}

mi_failure <- NULL
if (!run_primary_mi) {
  cat("\n欠測率が5%未満のため、多重補完感度分析は実施しない（計画書第7章）。\n")
} else if (!has_mice) {
  mi_failure <- "多重補完が必要ですが、'mice' パッケージがありません。"
  warning(mi_failure, " 探索的解析を出力した後、解析未完了として停止します。")
} else {
  tryCatch({
  if (!nzchar(MI_APPROVED_BY) || !nzchar(MI_APPROVED_DATE)) {
    stop("MI方法・回数に関する承認者/承認日が未記入です。解析前にSAP/メモランダムで確定してください。")
  }
  cat("\n", strrep("=", 65), "\n表8: 感度分析 — 多重補完法（計画書第7章）\n", sep = "")
  cat(sprintf("  補完法=%s, 補完数 m=%d, 反復=%d, seed=%d（計画書には詳細未規定）\n",
              MI_METHOD, MI_M, MI_MAXIT, MI_SEED))
  if (nzchar(MI_APPROVED_BY) && nzchar(MI_APPROVED_DATE)) {
    cat(sprintf("  統計解析責任者による承認: %s（%s）\n",
                MI_APPROVED_BY, MI_APPROVED_DATE))
  } else {
    cat("  統計解析責任者による承認: 未記入。盲検解除前に承認を得て\n",
        "    MI_APPROVED_BY / MI_APPROVED_DATE に記入すること。\n", sep = "")
  }
  cat("  対象集団: ", ANALYSIS_SET, "集団の全患者×期（2期）。\n", sep = "")
  cat("  補完対象: 各期の呼吸困難NRS（介入前・5分後）。介入を実施できなかった期の\n")
  cat("            アウトカムも欠測として補完（解釈と欠測機構を統計家に確認）。\n")
  cat("  補完モデルの説明変数: 順序、年齢、性別、SOFA、および他期・他時点のNRS。\n")
  cat("  統合: Rubinの規則（Barnard-Rubin自由度調整）。\n")

  # 患者単位（横持ち）で補完する。クロスオーバーの相関構造を保つため、
  # 両期・両時点のNRSを同一行に置く。
  w <- data.frame(
    patient_id = df_itt$patient_key,
    seq = df_itt$Sequence,
    age = df_itt$Age,
    sex = df_itt$Female,
    sofa = df_itt[["SOFA score"]],
    nrs_t0_p1 = df_itt[["Dyspnea-NRS_pre1"]],
    nrs_t5_p1 = df_itt[["Dyspnea-NRS_post1"]],
    nrs_t0_p2 = df_itt[["Dyspnea-NRS_pre2"]],
    nrs_t5_p2 = df_itt[["Dyspnea-NRS_post2"]],
    stringsAsFactors = FALSE
  )
  impute_vars <- c("age", "sex", "sofa",
                   "nrs_t0_p1", "nrs_t5_p1", "nrs_t0_p2", "nrs_t5_p2")
  w_imp_in <- w[, c("seq", impute_vars)]

  meth <- rep("", ncol(w_imp_in)); names(meth) <- names(w_imp_in)
  meth[impute_vars] <- MI_METHOD
  meth[vapply(w_imp_in, function(z) !anyNA(z), logical(1))] <- ""
  pred <- mice::make.predictorMatrix(w_imp_in)

  imp <- mice::mice(w_imp_in, m = MI_M, method = meth, predictorMatrix = pred,
                    maxit = MI_MAXIT, seed = MI_SEED, printFlag = FALSE)

  est_list <- list(); se_list <- list(); dfcom_vec <- numeric(0)
  for (i in seq_len(MI_M)) {
    ci <- mice::complete(imp, i)
    ci$patient_id <- w$patient_id
    long_i <- do.call(rbind, lapply(1:2, function(per) {
      data.frame(
        patient_id = ci$patient_id,
        seq = ci$seq,
        period = per,
        trt = ifelse((ci$seq == 0 & per == 1) | (ci$seq == 1 & per == 2),
                     "Trt_A", "Trt_B"),
        age = ci$age, sex = ci$sex, sofa = ci$sofa,
        dNRS = ci[[paste0("nrs_t5_p", per)]] - ci[[paste0("nrs_t0_p", per)]],
        stringsAsFactors = FALSE)
    }))
    long_i$patient_id <- factor(long_i$patient_id)
    long_i$seq_f <- factor(long_i$seq, levels = c(0, 1), labels = c("Seq0", "Seq1"))
    long_i$period_f <- factor(long_i$period, levels = c(1, 2))
    long_i$trt_f <- factor(long_i$trt, levels = c("Trt_A", "Trt_B"))
    long_i$sex_f <- factor(long_i$sex, levels = c(0, 1))
    fit_i <- nlme::lme(dNRS ~ trt_f + period_f + seq_f + age + sex_f + sofa,
                       random = ~ 1 | patient_id, data = long_i, method = "REML",
                       control = nlme::lmeControl(msMaxIter = 200, niterEM = 50))
    tt <- summary(fit_i)$tTable
    est_list[[i]] <- tt[, "Value"]
    se_list[[i]] <- tt[, "Std.Error"]
    dfcom_vec <- tt[, "DF"]
  }
  est_mat <- do.call(rbind, est_list)
  se_mat <- do.call(rbind, se_list)
  pooled <- pool_rubin(est_mat, se_mat, dfcom_vec)
  cat("\n統合固定効果（両側5%、95%信頼区間）\n")
  print(pooled, row.names = FALSE, digits = 4)
  cat("\n治療効果の統合推定 = trt_fTrt_B の行。主解析（観測データのLMM）と比較すること。\n")
  cat(sprintf("持ち越し効果（seq_fSeq1）の統合p値: %.4f（計画書第7章の有意水準 両側10%%）\n",
              pooled$p[pooled$Term == "seq_fSeq1"]))
  }, error = function(e) {
    mi_failure <<- conditionMessage(e)
    warning("多重補完感度分析が完了しませんでした: ", mi_failure)
  })
}

# ------------------------------------------------------------------------------
# 9. 表9: 事後の探索的解析 — 全評価項目の調整LMM
#   モデル:
#     全体: dY ~ trt_f + period_f + seq_f + age + sex_f + sofa + (1 | patient_id)
#     期別: dY ~ trt_f * period_f + age + sex_f + sofa + (1 | patient_id)（表4と同じ）
#   多重性: 計画書に調整の規定はない。参考として、事後追加の6項目（全体の治療効果）
#     について Holm 法の調整p値を併記する（判定には用いない）。
#   出力: コンソール表示に加え、CSV（UTF-8 BOM付き、Excelで開ける）を保存する。
# ------------------------------------------------------------------------------
cat("\n", strrep("=", 65),
    "\n表9: 事後の探索的解析 — 全評価項目の調整LMM（計画書・SAP規定外）\n", sep = "")
cat("推定値は Trt_B - Trt_A（盲検解除前）。変化量 = T5 - T0。\n")
cat("探索的6項目のHolm調整p値は参考のみ。期間別は治療×期間交互作用モデル（表4と同じ）。\n")

POSTHOC_OUTCOMES <- c(NRS = "呼吸困難NRS", ICRDOS = "IC-RDOS", P01 = "P0.1",
                      ANX = "不安NRS", RR = "呼吸回数", SpO2 = "SpO2",
                      SBP = "収縮期血圧", DBP = "拡張期血圧", HR = "脈拍数",
                      Ftemp = "顔面皮膚温度")
POSTHOC_PRESPECIFIED <- c("NRS", "ICRDOS", "P01", "ANX")   # 計画書第7章でLMM規定あり
POSTHOC_ADDED <- setdiff(names(POSTHOC_OUTCOMES), POSTHOC_PRESPECIFIED)

posthoc_one <- function(code) {
  y <- paste0("d", code)
  base <- data.frame(Code = code, Outcome = POSTHOC_OUTCOMES[[code]],
                     Position = if (code %in% POSTHOC_PRESPECIFIED)
                       "計画書規定（表3〜5の再掲）" else "事後追加（探索的）",
                     stringsAsFactors = FALSE)
  na_row <- data.frame(N_obs = NA_integer_, N_patients = NA_integer_,
                       Estimate = NA_real_, SE = NA_real_, DF = NA_real_,
                       CI_lower = NA_real_, CI_upper = NA_real_,
                       p = NA_real_,
                       P1_Estimate = NA_real_, P1_CI_lower = NA_real_,
                       P1_CI_upper = NA_real_, P1_p = NA_real_,
                       P2_Estimate = NA_real_, P2_CI_lower = NA_real_,
                       P2_CI_upper = NA_real_, P2_p = NA_real_)
  d_sub <- if (code == "P01") subset(dat, vent == 1L) else dat
  if (all(is.na(d_sub[[y]])) || length(unique(stats::na.omit(d_sub[[y]]))) < 2L) {
    return(cbind(base, na_row, Note = "変化量が全て欠測または一定のため推定不能"))
  }
  # 全体の治療効果（主要解析と同じ固定効果）
  overall <- tryCatch({
    f1 <- stats::as.formula(paste(y, "~ trt_f + period_f + seq_f + age + sex_f + sofa"))
    m1 <- fit_lmm(f1, d_sub, paste0(code, "（全体）"), quiet = TRUE)
    r <- summary(m1$fit)$tTable["trt_fTrt_B", ]
    q <- stats::qt(0.975, r[["DF"]])
    list(ok = TRUE, n_obs = nrow(m1$data),
         n_pt = length(unique(m1$data$patient_id)),
         model = m1$fit, analyzed = m1$data,
         est = r[["Value"]], se = r[["Std.Error"]], df = r[["DF"]],
         lo = r[["Value"]] - q * r[["Std.Error"]],
         hi = r[["Value"]] + q * r[["Std.Error"]], p = r[["p-value"]])
  }, error = function(e) list(ok = FALSE, msg = conditionMessage(e)))
  if (!overall$ok) return(cbind(base, na_row, Note = paste("全体モデル推定不能:", overall$msg)))
  out <- na_row
  out$N_obs <- overall$n_obs; out$N_patients <- overall$n_pt
  out$Estimate <- overall$est; out$SE <- overall$se; out$DF <- overall$df
  out$CI_lower <- overall$lo; out$CI_upper <- overall$hi; out$p <- overall$p
  note <- ""
  # 期別の治療効果（表4と同じ治療×期間交互作用モデル）
  per <- tryCatch({
    f2 <- stats::as.formula(paste(y, "~ trt_f * period_f + age + sex_f + sofa"))
    m2 <- fit_lmm(f2, d_sub, paste0(code, "（期別）"), quiet = TRUE)
    emm <- emmeans::emmeans(m2$fit, specs = ~ trt_f | period_f, data = m2$data)
    as.data.frame(summary(
      emmeans::contrast(emm, method = list(B_minus_A = c(-1, 1)), by = "period_f"),
      infer = c(TRUE, TRUE), level = 0.95, adjust = "none"))
  }, error = function(e) conditionMessage(e))
  if (is.data.frame(per)) {
    for (k in 1:2) {
      rr <- per[as.character(per$period_f) == as.character(k), ]
      if (nrow(rr) == 1L) {
        out[[paste0("P", k, "_Estimate")]] <- rr$estimate
        out[[paste0("P", k, "_CI_lower")]] <- rr$lower.CL
        out[[paste0("P", k, "_CI_upper")]] <- rr$upper.CL
        out[[paste0("P", k, "_p")]]        <- rr$p.value
      }
    }
  } else {
    note <- paste("期別モデル推定不能:", per)
  }
  cbind(base, out, Note = note)
}

posthoc_tab <- do.call(rbind, lapply(names(POSTHOC_OUTCOMES), posthoc_one))
rownames(posthoc_tab) <- NULL
# 参考: 追加6項目を検定ファミリーとするHolm調整（推定不能のNAも母数に含む）
posthoc_tab$p_Holm_added_ref <- NA_real_
idx_add <- which(posthoc_tab$Code %in% POSTHOC_ADDED)
if (length(idx_add)) {
  posthoc_tab$p_Holm_added_ref[idx_add] <- stats::p.adjust(
    posthoc_tab$p[idx_add], method = "holm", n = length(POSTHOC_ADDED))
}

fmt_ci <- function(e, l, u) ifelse(is.na(e), "—", sprintf("%.2f [%.2f, %.2f]", e, l, u))
fmt_p  <- function(p) ifelse(is.na(p), "—", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
show_tab <- data.frame(
  評価項目 = posthoc_tab$Outcome,
  位置づけ = posthoc_tab$Position,
  観測数 = posthoc_tab$N_obs,
  患者数 = posthoc_tab$N_patients,
  全体_B_A_95CI = fmt_ci(posthoc_tab$Estimate, posthoc_tab$CI_lower, posthoc_tab$CI_upper),
  全体_SE = posthoc_tab$SE,
  全体_DF = posthoc_tab$DF,
  全体_p = fmt_p(posthoc_tab$p),
  Holm_p_参考 = fmt_p(posthoc_tab$p_Holm_added_ref),
  期1_B_A_95CI = fmt_ci(posthoc_tab$P1_Estimate, posthoc_tab$P1_CI_lower, posthoc_tab$P1_CI_upper),
  期1_p = fmt_p(posthoc_tab$P1_p),
  期2_B_A_95CI = fmt_ci(posthoc_tab$P2_Estimate, posthoc_tab$P2_CI_lower, posthoc_tab$P2_CI_upper),
  期2_p = fmt_p(posthoc_tab$P2_p),
  備考 = posthoc_tab$Note,
  check.names = FALSE, stringsAsFactors = FALSE)
print(show_tab, row.names = FALSE, right = FALSE)
cat("\n注: P0.1はvent=1の観測に限定。SpO2などの残差分布と外れ値を確認すること。\n")

posthoc_csv <- "FANTASTIC_table9_posthoc_LMM_all_outcomes.csv"
con <- file(posthoc_csv, open = "w", encoding = "UTF-8")
cat("\ufeff", file = con)
utils::write.csv(posthoc_tab, con, row.names = FALSE)
close(con)
cat("表9の数値をCSVに保存: ", normalizePath(posthoc_csv), "\n", sep = "")

cat("\n", strrep("=", 65), "\n再現性情報\n", sep = "")
print(utils::sessionInfo())
if (!is.null(mi_failure)) {
  stop("解析未完了：多重補完感度分析が必要ですが失敗しました。原因：",
       mi_failure, call. = FALSE)
}
cat("\n解析終了。Trt_A / Trt_B と 顔／足 の対応づけは盲検解除後に行うこと。\n")

suppressMessages({library(readxl); library(ggplot2)})
src <- readLines("face_temp_dyspnea_correlation.R")
eval(parse(text = src[1:(grep("^# ---- 2\\.", src) - 1)]))   # data import + long format
sp <- cor.test(face$dTemp, face$dNRS, method = "spearman", exact = FALSE)
set.seed(20251126)
b <- replicate(5000, { i <- sample(nrow(face), replace = TRUE)
  if (length(unique(face$dTemp[i])) > 1 && length(unique(face$dNRS[i])) > 1) cor(face$dTemp[i], face$dNRS[i], method = "spearman") else NA })
ci <- quantile(b, c(.025, .975), na.rm = TRUE)
lab <- sprintf("Spearman \u03c1 = %.2f\n(95%% CI, %.2f to %.2f)\np = %.3f", sp$estimate, ci[1], ci[2], sp$p.value)
face$Period <- factor(paste("Period", face$period))
set.seed(3)
p <- ggplot(face, aes(dTemp, dNRS, colour = Period, shape = Period)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey70", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey70", linewidth = 0.3) +
  geom_point(size = 2, stroke = 0.3, position = position_jitter(width = 0.02, height = 0.12, seed = 3)) +
  annotate("text", x = -2.1, y = 2.3, label = lab, hjust = 0, vjust = 1, size = 2.5, lineheight = 0.95) +
  scale_colour_manual(values = c("Period 1" = "#0072B2", "Period 2" = "#56B4E9")) +
  scale_shape_manual(values = c("Period 1" = 16, "Period 2" = 15)) +
  scale_x_continuous(limits = c(-2.15, 0.1), breaks = seq(-2, 0, 0.5)) +
  scale_y_continuous(limits = c(-5.5, 2.5), breaks = -5:2) +
  labs(x = "Change in facial skin temperature (\u00b0C)", y = "Change in dyspnea NRS (points)", colour = NULL, shape = NULL) +
  theme_classic(base_size = 8, base_family = "Arial") +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3), axis.text = element_text(colour = "black"))
ggsave("Supplementary_Figure_S1.png", p, width = 3.4, height = 3.4, dpi = 300)
ggsave("Supplementary_Figure_S1.pdf", p, width = 3.4, height = 3.4, device = cairo_pdf)
cat(lab, "\n")
