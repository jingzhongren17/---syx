##@@ REQUIRED PACKAGES @@##
library("httr")
library("RCurl")
url  <- "https://osf.io/yg7ts/?action=download"
resp <- GET(url, write_disk(tmp <- tempfile(fileext = ".csv")))
data <- read.csv(tmp)
library("effectsize") 

##@@ DATA LOADING @@##
#@ NOTE: Data must be loaded from OSF directly and NOT rely on any local files.
# file <- getOSFfile("yg7ts")   # ← 修改第一处
# data <- read.csv(file)        # ← 修改第二处

##@@ DATA MANIPULATION @@##
#@ NOTE: Include here ALL difference between OSF data and data used in analysis
#@ TIP: You will want to learn all about dplyr for manipulating data.
attraction.composite <- rowMeans(data[, 18:20], na.rm = T)

##@@ DATA ANLAYSIS @@##
#@ NOTE: Include a print or sumarry call on the resulting object
results <- aov(attraction.composite ~ data$Condition)

##@@ STATISTIC @@##
unlist(summary(results))["F value1"]

##@@ P-VALUE @@##
unlist(summary(results))["Pr(>F)1"]

##@@ SAMPLE SIZE @@##
nrow(data)

##@@ EFFECT SIZE @@##
eta_squared(results)   # ← 修改第三处：替换 etasq(results)[1, ]

##@@ AGREEMENT WITH AUTHORS @@##
TRUE