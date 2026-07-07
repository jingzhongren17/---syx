# ── 加载包 ────────────────────────────────────────────────────
install.packages(c("rstatix", "dplyr", "ggplot2"))
library("httr")
library("dplyr")      # 数据处理管道
library("rstatix")    # 整洁 ANOVA 输出
library("ggplot2")    # 可视化

# ── 下载数据（与原始代码相同）──────────────────────────────────
url  <- "https://osf.io/yg7ts/?action=download"
resp <- GET(url, write_disk(tmp <- tempfile(fileext = ".csv")))
data <- read.csv(tmp)

# ── 核心差异：用管道符整合所有步骤 ───────────────────────────
results_tidy <- data |>
  mutate(
    # 合成因变量（同原始代码，但放在管道里）
    attraction = rowMeans(across(18:20), na.rm = TRUE)
  ) |>
  # 单因素 ANOVA，一步输出整洁表格
  anova_test(attraction ~ Condition)

# ── 直接输出整洁结果（不需要 unlist/summary）──────────────────
print(results_tidy)

# ── 获取效应量（rstatix 已内置 ges = η²）─────────────────────
# 结果表格里的 ges 列就是 generalized eta squared
cat("η² (ges)：", results_tidy$ges, "\n")
cat("F 值：",     results_tidy$F,   "\n")
cat("p 值：",     results_tidy$p,   "\n")
cat("N   ：",     nrow(data),       "\n")

# ── 额外：可视化各组分布（原始代码没有）──────────────────────
data |>
  mutate(attraction = rowMeans(across(18:20), na.rm = TRUE)) |>
  ggplot(aes(x = Condition, y = attraction, fill = Condition)) +
  geom_boxplot(alpha = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.5) +
  stat_summary(fun = mean, geom = "point",
               shape = 18, size = 4, color = "black") +
  labs(title = "各条件吸引力评分分布",
       subtitle = "Frank & Holubar (2015) 复现研究",
       y = "吸引力差异评分", x = "实验条件") +
  theme_classic() +
  theme(legend.position = "none")