library("httr")
library("car")      
library("effectsize") 

url  <- "https://osf.io/yg7ts/?action=download"
resp <- GET(url, write_disk(tmp <- tempfile(fileext = ".csv")))
data <- read.csv(tmp)
attraction.composite <- rowMeans(data[, 18:20], na.rm = TRUE)

model <- lm(attraction.composite ~ data$Condition)
summary(model)
Anova(model, type = 2)

anova_table <- Anova(model, type = 2)
cat("F 值：", anova_table$`F value`[1], "\n")
cat("p 值：", anova_table$`Pr(>F)`[1],  "\n")
cat("N   ：", nrow(data), "\n")
eta_squared(model)