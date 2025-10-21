rm(list = ls())
### 加载表达数据，这是vst标准化后的数据
load(file = "output/exprSet_heatmap.Rdata")
exprSet <- as.data.frame(t(exprSet))
library(ggstatsplot)
ggscatterstats(
  data = exprSet,
  x = KPNA2,
  y = MYC,
  marginal.type = "densigram"
)

