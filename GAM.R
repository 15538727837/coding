# 加载必要的包
if (!require("mgcv")) install.packages("mgcv")
if (!require("car")) install.packages("car")
if (!require("readxl")) install.packages("readxl")
if (!require("corrplot")) install.packages("corrplot")
if (!require("MASS")) install.packages("MASS")
if (!require("moments")) install.packages("moments")
if (!require("lmtest")) install.packages("lmtest")
if (!require("knitr")) install.packages("knitr")
if (!require("kableExtra")) install.packages("kableExtra")

library(mgcv)
library(car)
library(readxl)
library(corrplot)
library(MASS)
library(moments)
library(lmtest)
library(knitr)
library(kableExtra)

# ----------------------
# 函数定义
# ----------------------
extract_smooth_tests <- function(model) {
  s <- summary(model)
  stat_col <- ifelse("F" %in% colnames(s$s.table), "F", "Chi.sq")
  tests <- data.frame(
    Environmental_Factor = rownames(s$s.table),
    EDF = round(s$s.table[, "edf"], 2),
    Ref_df = round(s$s.table[, "Ref.df"], 2),
    Statistic_Type = ifelse(stat_col == "F", "F", "χ²"),
    Statistic_Value = round(s$s.table[, stat_col], 3),
    p_value = round(s$s.table[, "p-value"], 4),
    Significance = cut(s$s.table[, "p-value"],
                       breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                       labels = c("***", "**", "*", "ns"))
  )
  return(tests)
}

calculate_model_metrics <- function(model, model_name) {
  s <- summary(model)
  scale_param <- ifelse(family(model)$family %in% c("quasipoisson", "poisson"), 
                        s$dispersion,
                        sd(resid(model))^2)
  metrics <- data.frame(
    Model = model_name,
    Family = paste(family(model)$family, "(", family(model)$link, ")", sep=""),
    Deviance_Explained = round(s$dev.expl * 100, 2),
    Scale_Parameter = round(scale_param, 4),
    AIC = ifelse(!is.null(AIC(model)), round(AIC(model), 1), NA),
    GCV_UBRE = ifelse(!is.null(model$gcv.ubre), round(model$gcv.ubre, 3), NA),
    REML_Score = ifelse(!is.null(model$reml.scale), round(model$reml.scale, 3), NA)
  )
  return(metrics)
}

# 修复的共曲率计算函数
calculate_concurvity <- function(model) {
  tryCatch({
    # 计算共曲率
    concurvity_result <- concurvity(model, full = TRUE)
    
    # 调试信息
    message("共曲率矩阵结构:")
    message("行名: ", paste(rownames(concurvity_result), collapse = ", "))
    message("列名: ", paste(colnames(concurvity_result), collapse = ", "))
    
    # 提取光滑项名称（排除参数项）
    smooth_terms <- grep("^s\\(", colnames(concurvity_result), value = TRUE)
    message("检测到的光滑项: ", paste(smooth_terms, collapse = ", "))
    
    if (length(smooth_terms) == 0) {
      message("未找到光滑项，使用所有列（排除'para'）")
      smooth_terms <- setdiff(colnames(concurvity_result), "para")
    }
    
    # 提取环境因子名称
    factor_names <- sub("^s\\(([^,]+).*\\)", "\\1", smooth_terms)
    message("提取的环境因子: ", paste(factor_names, collapse = ", "))
    
    # 选择估计行（优先使用estimate，否则使用第一行）
    if ("estimate" %in% rownames(concurvity_result)) {
      estimate_row <- "estimate"
    } else if (nrow(concurvity_result) > 0) {
      estimate_row <- rownames(concurvity_result)[1]
      message("使用第一行作为估计: ", estimate_row)
    } else {
      stop("共曲率矩阵为空")
    }
    
    # 提取估计值
    concurv_vals <- concurvity_result[estimate_row, smooth_terms, drop = FALSE]
    
    # 计算每个因子的最大共曲率（排除自身）
    max_concurvity <- numeric(length(smooth_terms))
    names(max_concurvity) <- factor_names
    
    for (i in seq_along(smooth_terms)) {
      term <- smooth_terms[i]
      other_terms <- setdiff(smooth_terms, term)
      
      if (length(other_terms) > 0) {
        # 提取当前项与其他项的共曲率
        term_concurv <- as.numeric(concurv_vals[1, other_terms])
        
        # 过滤有效值
        valid_vals <- term_concurv[!is.na(term_concurv) & term_concurv >= 0 & term_concurv <= 1.0]
        
        if (length(valid_vals) > 0) {
          max_concurvity[i] <- max(valid_vals)
        } else {
          max_concurvity[i] <- NA
        }
        
        message("因子 ", factor_names[i], " 与其他因子的共曲率: ", 
                paste(round(term_concurv, 3), collapse = ", "))
      } else {
        max_concurvity[i] <- NA
      }
    }
    
    return(max_concurvity)
    
  }, error = function(e) {
    message("共曲率计算错误: ", e$message)
    return(NA)
  })
}

# ----------------------
# 数据读取与预处理
# ----------------------
excel_path <- ""
dat <- read_excel(path = excel_path, sheet = 3)
dat <- dat[, -1]
required_cols <- c("X", "WT", "TN", "COD", "TP", "RWCS")
dat <- dat[, required_cols]
dat[, -1] <- lapply(dat[, -1], as.numeric)
dat$log_X <- log(dat$X + 1)
dat$X <- as.integer(round(dat$X))

# ----------------------
# 模型拟合
# ----------------------
# 共线性诊断
vif_result <- vif(lm(X ~ WT + TN + COD + TP + RWCS, data = dat))

# 多模型比较
model_qp <- gam(
  formula = X ~ s(WT, k=4, bs='cr') + s(TN, k=4, bs='cr') + 
    s(COD, k=4, bs='cr') + s(TP, k=4, bs='cr') + s(RWCS, k=4, bs='cr'),
  data = dat, family = quasipoisson(link = "log"), method = "REML"
)

model_gaussian <- gam(
  formula = log_X ~ s(WT, k=4, bs='cr') + s(TN, k=4, bs='cr') + 
    s(COD, k=4, bs='cr') + s(TP, k=4, bs='cr') + s(RWCS, k=4, bs='cr'),
  data = dat, family = gaussian(link = "identity"), method = "REML"
)

# 模型选择
model_metrics <- rbind(
  calculate_model_metrics(model_qp, "Quasi-Poisson"),
  calculate_model_metrics(model_gaussian, "Gaussian(log-transform)")
)

best_idx <- which.min(c(model_metrics$AIC[1], model_metrics$AIC[2]))
best_model <- if (best_idx == 1) model_qp else model_gaussian
best_metric <- model_metrics[best_idx, ]

# ----------------------
# 提取所有诊断结果
# ----------------------
best_summary <- summary(best_model)
smooth_tests <- extract_smooth_tests(best_model)

# 使用修复的共曲率计算函数
concurvity_values <- calculate_concurvity(best_model)

# 残差诊断
residuals <- resid(best_model, type = ifelse(family(best_model)$family == "quasipoisson", "pearson", "deviance"))
norm_test <- shapiro.test(residuals)
acf_test <- Box.test(residuals, type = "Ljung-Box", lag = 3)

# White异方差检验
fitted_vals <- fitted(best_model)
observed_vals <- if (best_metric$Model == "Gaussian(log-transform)") dat$log_X else dat$X
resid_sq <- residuals^2
white_model <- lm(resid_sq ~ fitted_vals + I(fitted_vals^2))
white_stat <- nrow(dat) * summary(white_model)$r.squared
white_df <- 2
white_p <- 1 - pchisq(white_stat, white_df)

# 预测性能
r_squared <- cor(observed_vals, fitted_vals)^2
rmse <- sqrt(mean((observed_vals - fitted_vals)^2))

# ----------------------
# 图形输出部分
# ----------------------

# 1. 残差诊断图
cat("\n=== 生成残差诊断图 ===\n")
par(mfrow = c(2, 3), mar = c(4, 4, 3, 2))

# Q-Q图
qqnorm(residuals, main = "Q-Q Plot: Residual Normality", 
       xlab = "Theoretical Quantiles", ylab = "Sample Quantiles")
qqline(residuals, col = "red", lwd = 2)
grid()

# 残差vs拟合值
plot(fitted_vals, residuals, 
     xlab = "Fitted Values", ylab = "Residuals",
     main = "Residuals vs Fitted", pch = 19, col = rgb(0, 0, 1, 0.6))
abline(h = 0, col = "red", lty = 2, lwd = 2)
lines(lowess(fitted_vals, residuals), col = "red", lwd = 2)
grid()

# 观测值vs拟合值
plot(observed_vals, fitted_vals, 
     xlab = "Observed Values", ylab = "Fitted Values",
     main = "Observed vs Fitted", pch = 19, col = rgb(0, 0.5, 0, 0.6))
abline(0, 1, col = "red", lty = 2, lwd = 2)
grid()

# 残差直方图
hist(residuals, freq = FALSE, breaks = 15, 
     xlab = "Residuals", ylab = "Density", 
     main = "Residual Distribution", col = "lightblue")
lines(density(residuals), col = "red", lwd = 2)
curve(dnorm(x, mean = mean(residuals), sd = sd(residuals)), 
      add = TRUE, col = "blue", lty = 2, lwd = 2)
legend("topright", legend = c("Kernel Density", "Normal Distribution"), 
       col = c("red", "blue"), lty = c(1, 2), bty = "n", cex = 0.8)
grid()

# ACF图
acf(residuals, main = "ACF: Residual Autocorrelation", 
    xlab = "Lag", ylab = "Autocorrelation")
grid()

# 尺度位置图
sqrt_abs_resid <- sqrt(abs(residuals))
plot(fitted_vals, sqrt_abs_resid,
     xlab = "Fitted Values", ylab = expression(sqrt("|Residuals|")),
     main = "Scale-Location Plot", pch = 19, col = rgb(0.5, 0, 0.5, 0.6))
lines(lowess(fitted_vals, sqrt_abs_resid), col = "red", lwd = 2)
grid()

# 2. 环境因子光滑函数图
cat("\n=== 生成环境因子光滑函数图 ===\n")
factor_colors <- c(
  "WT" = "#1f77b4", "TN" = "#ff7f0e", "COD" = "#2ca02c", 
  "TP" = "#d62728", "RWCS" = "#9467bd"
)
shade_colors <- lapply(factor_colors, function(col) rgb(t(col2rgb(col)/255), alpha = 0.3))
factor_labels <- c(
  "WT" = "Water Temperature (WT)", 
  "TN" = "Total Nitrogen (TN)", 
  "COD" = "Chemical Oxygen Demand (COD)",
  "TP" = "Total Phosphorus (TP)", 
  "RWCS" = "RWCS"
)

par(mfrow = c(2, 3), mar = c(4.5, 4.5, 3, 1), cex.lab = 1.0, cex.axis = 0.9)

# 绘制每个环境因子的光滑效应
factor_names <- c("WT", "TN", "COD", "TP", "RWCS")
for (i in 1:5) {
  factor_name <- factor_names[i]
  plot(
    best_model,
    select = i,
    shade = TRUE,
    shade.col = shade_colors[[factor_name]],
    col = factor_colors[[factor_name]],
    lwd = 2.5,
    residuals = TRUE,
    pch = 20,
    cex = 1.0,
    col.residuals = "gray60",
    xlab = factor_labels[[factor_name]],
    ylab = if (best_metric$Model == "Quasi-Poisson") "Smooth Effect on log(X)" else "Smooth Effect on log(X+1)",
    main = paste(factor_labels[[factor_name]], "\nEDF =", 
                 round(best_summary$s.table[i, "edf"], 2)),
    las = 1
  )
  grid()
}

# 添加模型信息图
plot.new()
text(0.5, 0.7, "Model Information", cex=1.5, font=2)
text(0.5, 0.6, paste("Family:", best_metric$Family), cex=1.0)
text(0.5, 0.5, paste("Dev.Explained:", best_metric$Deviance_Explained, "%"), cex=1.0)
text(0.5, 0.4, paste("AIC:", round(AIC(best_model), 1)), cex=1.0)
text(0.5, 0.3, paste("Scale Param:", round(best_summary$dispersion, 3)), cex=1.0)
text(0.5, 0.2, paste("Sample Size:", nrow(dat)), cex=1.0)

# 3. GAM检查图
cat("\n=== 生成GAM检查图 ===\n")
par(mfrow = c(2, 2))
gam.check(best_model)
title("GAM Diagnostic Plots", outer = TRUE, line = -1)

# 重置图形参数
par(mfrow = c(1, 1))

# ----------------------
# 结果汇总表格 - 控制台输出
# ----------------------
cat("\n# GAM Analysis Complete Results Summary\n\n")

# 表1: 模型基本信息
cat("## Table 1: Model Specification and Selection\n")
model_spec_table <- data.frame(
  Parameter = c("Selected Model", "Family", "Link Function", "Smoothing Basis", 
                "Smoothing Parameter Method", "Maximum Basis Dimension (k)"),
  Value = c(best_metric$Model,
            family(best_model)$family,
            family(best_model)$link,
            "Cubic regression splines (bs='cr')",
            "REML",
            "4")
)
print(kable(model_spec_table, format = "simple", align = c('l', 'l')))

# 表2: 模型选择指标
cat("\n## Table 2: Model Selection Metrics\n")
selection_table <- data.frame(
  Metric = c("Deviance Explained (%)", "AIC", "GCV/UBRE Score", 
             "Scale Parameter", "REML Score"),
  Value = c(sprintf("%.2f", best_metric$Deviance_Explained),
            sprintf("%.1f", best_metric$AIC),
            sprintf("%.3f", best_metric$GCV_UBRE),
            sprintf("%.4f", best_metric$Scale_Parameter),
            sprintf("%.3f", best_metric$REML_Score))
)
print(kable(selection_table, format = "simple", align = c('l', 'r')))

# 表3: 光滑项检验结果
cat("\n## Table 3: Smooth Term Significance Tests\n")
smooth_results_table <- smooth_tests
# 添加共曲率信息
if (!is.na(concurvity_values[1])) {
  concurvity_df <- data.frame(
    Environmental_Factor = names(concurvity_values),
    Max_Concurvity = round(concurvity_values, 4)
  )
  smooth_results_table <- merge(smooth_tests, concurvity_df, by = "Environmental_Factor", all.x = TRUE)
} else {
  smooth_results_table$Max_Concurvity <- NA
}

# 重命名列以更清晰
colnames(smooth_results_table) <- c("Environmental Factor", "EDF", "Ref.df", "Stat Type", 
                                    "Stat Value", "p-value", "Significance", "Max Concurvity")
print(kable(smooth_results_table, format = "simple", align = c('l', 'r', 'r', 'c', 'r', 'r', 'c', 'r')))

# 表4: 共线性诊断
cat("\n## Table 4: Multicollinearity Diagnostics\n")
vif_table <- data.frame(
  `Environmental Factor` = names(vif_result),
  VIF = round(vif_result, 2)
)
print(kable(vif_table, format = "simple", align = c('l', 'r')))

# 表5: 残差诊断
cat("\n## Table 5: Residual Diagnostics\n")
residual_table <- data.frame(
  Test = c("Shapiro-Wilk Normality", "Ljung-Box Autocorrelation", "White Heteroscedasticity"),
  Statistic = c(sprintf("W = %.4f", norm_test$statistic),
                sprintf("χ² = %.4f", acf_test$statistic),
                sprintf("χ² = %.4f", white_stat)),
  `p-value` = c(sprintf("%.4f", norm_test$p.value),
                sprintf("%.4f", acf_test$p.value),
                sprintf("%.4f", white_p)),
  Conclusion = c(ifelse(norm_test$p.value > 0.05, "Normal", "Non-normal"),
                 ifelse(acf_test$p.value > 0.05, "No autocorrelation", "Autocorrelation present"),
                 ifelse(white_p > 0.05, "Homoscedastic", "Heteroscedastic")),
  check.names = FALSE
)
print(kable(residual_table, format = "simple", align = c('l', 'l', 'r', 'l')))

# 表6: 预测性能
cat("\n## Table 6: Model Predictive Performance\n")
performance_table <- data.frame(
  Metric = c("Pseudo-R²", "RMSE", "Residual Mean", "Residual SD"),
  Value = c(sprintf("%.4f", r_squared),
            sprintf("%.4f", rmse),
            sprintf("%.4f", mean(residuals)),
            sprintf("%.4f", sd(residuals)))
)
print(kable(performance_table, format = "simple", align = c('l', 'r')))

# 表7: 共曲率解读
cat("\n## Table 7: Concurvity Interpretation Guidelines\n")
concurvity_guide <- data.frame(
  `Concurvity Range` = c("< 0.5", "0.5 - 0.8", "> 0.8"),
  Interpretation = c("Safe (no nonlinear collinearity)", 
                     "Moderate concern", 
                     "Severe (factor removal recommended)"),
  check.names = FALSE
)
print(kable(concurvity_guide, format = "simple", align = c('c', 'l')))

# ----------------------
# 关键结果总结
# ----------------------
cat("\n# Key Results Summary\n\n")

cat("## Model Formula\n")
if (best_metric$Model == "Quasi-Poisson") {
  cat("log(E[X]) =", paste(deparse(best_model$formula[[3]]), collapse=" "), "\n")
} else {
  cat("log(X+1) =", paste(deparse(best_model$formula[[3]]), collapse=" "), "\n")
}

cat("\n## Significant Environmental Factors\n")
significant_factors <- smooth_tests$Environmental_Factor[smooth_tests$p_value < 0.05]
if (length(significant_factors) > 0) {
  for (factor in significant_factors) {
    p_val <- smooth_tests$p_value[smooth_tests$Environmental_Factor == factor]
    edf_val <- smooth_tests$EDF[smooth_tests$Environmental_Factor == factor]
    cat(sprintf("- %s (EDF = %.2f, p = %.4f)\n", factor, edf_val, p_val))
  }
} else {
  cat("- No significant environmental factors (p < 0.05)\n")
}

cat("\n## Critical Diagnostics\n")
cat(sprintf("- Link function: %s\n", family(best_model)$link))
cat(sprintf("- Total effective degrees of freedom: %.2f\n", sum(best_summary$edf)))
cat(sprintf("- Deviance explained: %.2f%%\n", best_metric$Deviance_Explained))
cat(sprintf("- Model selection: AIC = %.1f, GCV/UBRE = %.3f\n", best_metric$AIC, best_metric$GCV_UBRE))

if (!is.na(concurvity_values[1])) {
  high_conc <- concurvity_values[concurvity_values > 0.5]
  if (length(high_conc) > 0) {
    cat("- Concurvity concerns: ")
    cat(paste(names(high_conc), sprintf("(%.3f)", high_conc), collapse = ", "), "\n")
  } else {
    cat("- Concurvity: All factors < 0.5 (safe)\n")
  }
}

cat(sprintf("- Residual diagnostics: Normality (p = %.4f), Autocorrelation (p = %.4f)\n", 
            norm_test$p.value, acf_test$p.value))
cat(sprintf("- Predictive performance: R² = %.4f, RMSE = %.4f\n", r_squared, rmse))

# ----------------------
# 生成HTML格式的漂亮表格
# ----------------------
cat("\n# Generating formatted HTML tables...\n")

# 创建HTML报告
html_output <- function() {
  # 开始HTML文档
  html_content <- "<!DOCTYPE html>
<html>
<head>
  <title>GAM Analysis Results</title>
  <style>
    body { font-family: Arial, sans-serif; margin: 40px; }
    h1 { color: #2c3e50; border-bottom: 2px solid #3498db; padding-bottom: 10px; }
    h2 { color: #34495e; margin-top: 30px; }
    table { border-collapse: collapse; width: 100%; margin: 20px 0; }
    th, td { border: 1px solid #ddd; padding: 12px; text-align: left; }
    th { background-color: #3498db; color: white; }
    tr:nth-child(even) { background-color: #f2f2f2; }
    .significant { background-color: #d4edda; }
    .warning { background-color: #fff3cd; }
    .danger { background-color: #f8d7da; }
    .summary-box { background-color: #e8f4f8; padding: 15px; border-radius: 5px; margin: 20px 0; }
  </style>
</head>
<body>
  <h1>Generalized Additive Model (GAM) Analysis Results</h1>
  "
  
  # 表1: 模型基本信息
  html_content <- paste0(html_content, "
  <h2>Table 1: Model Specification</h2>
  <table>
    <tr><th>Parameter</th><th>Value</th></tr>
    <tr><td>Selected Model</td><td>", best_metric$Model, "</td></tr>
    <tr><td>Family</td><td>", family(best_model)$family, "</td></tr>
    <tr><td>Link Function</td><td>", family(best_model)$link, "</td></tr>
    <tr><td>Smoothing Basis</td><td>Cubic regression splines (bs='cr')</td></tr>
    <tr><td>Smoothing Parameter Method</td><td>REML</td></tr>
    <tr><td>Maximum Basis Dimension (k)</td><td>4</td></tr>
  </table>
  ")
  
  # 表2: 模型选择指标
  html_content <- paste0(html_content, "
  <h2>Table 2: Model Selection Metrics</h2>
  <table>
    <tr><th>Metric</th><th>Value</th></tr>
    <tr><td>Deviance Explained (%)</td><td>", sprintf("%.2f", best_metric$Deviance_Explained), "</td></tr>
    <tr><td>AIC</td><td>", sprintf("%.1f", best_metric$AIC), "</td></tr>
    <tr><td>GCV/UBRE Score</td><td>", sprintf("%.3f", best_metric$GCV_UBRE), "</td></tr>
    <tr><td>Scale Parameter</td><td>", sprintf("%.4f", best_metric$Scale_Parameter), "</td></tr>
    <tr><td>REML Score</td><td>", sprintf("%.3f", best_metric$REML_Score), "</td></tr>
  </table>
  ")
  
  # 表3: 光滑项检验结果
  html_content <- paste0(html_content, "
  <h2>Table 3: Smooth Term Significance Tests</h2>
  <table>
    <tr>
      <th>Environmental Factor</th>
      <th>EDF</th>
      <th>Ref.df</th>
      <th>Stat Type</th>
      <th>Stat Value</th>
      <th>p-value</th>
      <th>Significance</th>
      <th>Max Concurvity</th>
    </tr>
  ")
  
  for (i in 1:nrow(smooth_results_table)) {
    row_class <- ""
    if (!is.na(smooth_results_table$`p-value`[i]) && smooth_results_table$`p-value`[i] < 0.05) {
      row_class <- "significant"
    }
    if (!is.na(smooth_results_table$`Max Concurvity`[i]) && smooth_results_table$`Max Concurvity`[i] > 0.5) {
      if (smooth_results_table$`Max Concurvity`[i] > 0.8) {
        row_class <- "danger"
      } else {
        row_class <- "warning"
      }
    }
    
    html_content <- paste0(html_content, "
    <tr class='", row_class, "'>
      <td>", smooth_results_table$`Environmental Factor`[i], "</td>
      <td>", smooth_results_table$EDF[i], "</td>
      <td>", smooth_results_table$Ref.df[i], "</td>
      <td>", smooth_results_table$`Stat Type`[i], "</td>
      <td>", smooth_results_table$`Stat Value`[i], "</td>
      <td>", smooth_results_table$`p-value`[i], "</td>
      <td>", as.character(smooth_results_table$Significance[i]), "</td>
      <td>", ifelse(is.na(smooth_results_table$`Max Concurvity`[i]), "N/A", sprintf("%.4f", smooth_results_table$`Max Concurvity`[i])), "</td>
    </tr>
    ")
  }
  html_content <- paste0(html_content, "</table>")
  
  # 表4: 共线性诊断
  html_content <- paste0(html_content, "
  <h2>Table 4: Multicollinearity Diagnostics (VIF)</h2>
  <table>
    <tr><th>Environmental Factor</th><th>VIF</th></tr>
  ")
  for (i in 1:length(vif_result)) {
    vif_class <- ""
    if (vif_result[i] > 10) {
      vif_class <- "danger"
    } else if (vif_result[i] > 5) {
      vif_class <- "warning"
    }
    
    html_content <- paste0(html_content, "
    <tr class='", vif_class, "'>
      <td>", names(vif_result)[i], "</td>
      <td>", round(vif_result[i], 2), "</td>
    </tr>
    ")
  }
  html_content <- paste0(html_content, "</table>")
  
  # 表5: 残差诊断
  html_content <- paste0(html_content, "
  <h2>Table 5: Residual Diagnostics</h2>
  <table>
    <tr><th>Test</th><th>Statistic</th><th>p-value</th><th>Conclusion</th></tr>
  ")
  
  # 正态性检验行
  norm_class <- ifelse(norm_test$p.value > 0.05, "", "warning")
  html_content <- paste0(html_content, "
  <tr class='", norm_class, "'>
    <td>Shapiro-Wilk Normality</td>
    <td>W = ", sprintf("%.4f", norm_test$statistic), "</td>
    <td>", sprintf("%.4f", norm_test$p.value), "</td>
    <td>", ifelse(norm_test$p.value > 0.05, "Normal", "Non-normal"), "</td>
  </tr>
  ")
  
  # 自相关检验行
  acf_class <- ifelse(acf_test$p.value > 0.05, "", "warning")
  html_content <- paste0(html_content, "
  <tr class='", acf_class, "'>
    <td>Ljung-Box Autocorrelation</td>
    <td>χ² = ", sprintf("%.4f", acf_test$statistic), "</td>
    <td>", sprintf("%.4f", acf_test$p.value), "</td>
    <td>", ifelse(acf_test$p.value > 0.05, "No autocorrelation", "Autocorrelation present"), "</td>
  </tr>
  ")
  
  # 异方差检验行
  white_class <- ifelse(white_p > 0.05, "", "warning")
  html_content <- paste0(html_content, "
  <tr class='", white_class, "'>
    <td>White Heteroscedasticity</td>
    <td>χ² = ", sprintf("%.4f", white_stat), "</td>
    <td>", sprintf("%.4f", white_p), "</td>
    <td>", ifelse(white_p > 0.05, "Homoscedastic", "Heteroscedastic"), "</td>
  </tr>
  ")
  
  html_content <- paste0(html_content, "</table>")
  
  # 表6: 预测性能
  html_content <- paste0(html_content, "
  <h2>Table 6: Model Predictive Performance</h2>
  <table>
    <tr><th>Metric</th><th>Value</th></tr>
    <tr><td>Pseudo-R²</td><td>", sprintf("%.4f", r_squared), "</td></tr>
    <tr><td>RMSE</td><td>", sprintf("%.4f", rmse), "</td></tr>
    <tr><td>Residual Mean</td><td>", sprintf("%.4f", mean(residuals)), "</td></tr>
    <tr><td>Residual SD</td><td>", sprintf("%.4f", sd(residuals)), "</td></tr>
  </table>
  ")
  
  # 关键结果总结
  html_content <- paste0(html_content, "
  <div class='summary-box'>
    <h2>Key Results Summary</h2>
    <p><strong>Model Formula:</strong><br>")
  
  if (best_metric$Model == "Quasi-Poisson") {
    html_content <- paste0(html_content, "log(E[X]) = ", paste(deparse(best_model$formula[[3]]), collapse=" "))
  } else {
    html_content <- paste0(html_content, "log(X+1) = ", paste(deparse(best_model$formula[[3]]), collapse=" "))
  }
  
  html_content <- paste0(html_content, "</p>
    <p><strong>Significant Environmental Factors:</strong><br>")
  
  if (length(significant_factors) > 0) {
    for (factor in significant_factors) {
      p_val <- smooth_tests$p_value[smooth_tests$Environmental_Factor == factor]
      edf_val <- smooth_tests$EDF[smooth_tests$Environmental_Factor == factor]
      html_content <- paste0(html_content, "- ", factor, " (EDF = ", sprintf("%.2f", edf_val), 
                             ", p = ", sprintf("%.4f", p_val), ")<br>")
    }
  } else {
    html_content <- paste0(html_content, "- No significant environmental factors (p < 0.05)<br>")
  }
  
  html_content <- paste0(html_content, "</p>
    <p><strong>Critical Diagnostics:</strong><br>
    - Link function: ", family(best_model)$link, "<br>
    - Total effective degrees of freedom: ", sprintf("%.2f", sum(best_summary$edf)), "<br>
    - Deviance explained: ", sprintf("%.2f%%", best_metric$Deviance_Explained), "<br>
    - Model selection: AIC = ", sprintf("%.1f", best_metric$AIC), 
                         ", GCV/UBRE = ", sprintf("%.3f", best_metric$GCV_UBRE), "<br>
    - Residual diagnostics: Normality (p = ", sprintf("%.4f", norm_test$p.value), 
                         "), Autocorrelation (p = ", sprintf("%.4f", acf_test$p.value), ")<br>
    - Predictive performance: R² = ", sprintf("%.4f", r_squared), 
                         ", RMSE = ", sprintf("%.4f", rmse), "<br>
    </p>
  </div>
  ")
  
  # 结束HTML文档
  html_content <- paste0(html_content, "
  <p><em>Generated on: ", Sys.Date(), "</em></p>
  </body>
  </html>
  ")
  
  # 保存HTML文件
  writeLines(html_content, "GAM_Analysis_Results.html")
  cat("HTML report saved as: GAM_Analysis_Results.html\n")
}

# 执行HTML生成
tryCatch({
  html_output()
  cat("✓ HTML tables generated successfully!\n")
}, error = function(e) {
  cat("HTML generation failed:", e$message, "\n")
  cat("Please check if kableExtra package is properly installed.\n")
})

# ----------------------
# 保存详细结果
# ----------------------
detailed_results <- list(
  model_specification = model_spec_table,
  model_selection = selection_table,
  smooth_terms = smooth_results_table,
  multicollinearity = vif_table,
  residual_diagnostics = residual_table,
  predictive_performance = performance_table,
  concurvity_guidelines = concurvity_guide,
  best_model = best_model,
  best_model_summary = best_summary
)

cat("\n# All required elements for manuscript reporting:\n")
cat("✓ Link function:", family(best_model)$link, "\n")
cat("✓ Effective degrees of freedom (EDF) for each smooth term\n")
cat("✓ F/χ² statistics and p-values for smooth terms\n")
cat("✓ Concurvity diagnostics\n")
cat("✓ Residual Q-Q plots and ACF plots\n")
cat("✓ Explained deviance\n")
cat("✓ Cross-validation/AIC/UBRE model selection metrics\n")
cat("✓ Complete tabular summary for direct use in publication\n")
cat("✓ HTML report with formatted tables (GAM_Analysis_Results.html)\n")
cat("✓ Environmental factor smooth function plots\n")
cat("✓ Comprehensive residual diagnostic plots\n")
cat("✓ GAM diagnostic plots from gam.check()\n")
