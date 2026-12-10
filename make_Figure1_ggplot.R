setwd("~/LR_IC")
library(ggplot2)

sizes <- c(50, 100, 200, 500)

curve.files <- paste0("Figure1_curves_n", sizes, ".csv")


curve.list <- lapply(curve.files, read.csv)
curves <- do.call(rbind, curve.list)

plot.data <- rbind(
  data.frame(
    SampleSize = curves$SampleSize,
    Time = curves$Time,
    Method = "True",
    Survival = curves$True
  ),
  data.frame(
    SampleSize = curves$SampleSize,
    Time = curves$Time,
    Method = "UM",
    Survival = curves$UM
  ),
  data.frame(
    SampleSize = curves$SampleSize,
    Time = curves$Time,
    Method = "Lu",
    Survival = curves$Lu
  ),
  data.frame(
    SampleSize = curves$SampleSize,
    Time = curves$Time,
    Method = "ICsurv",
    Survival = curves$ICsurv
  ),
  data.frame(
    SampleSize = curves$SampleSize,
    Time = curves$Time,
    Method = "Zeng",
    Survival = curves$Zeng
  )
)

plot.data$Method <- factor(
  plot.data$Method,
  levels = c("True", "UM", "Lu", "Zeng", "ICsurv")
)

plot.data$SampleSize <- factor(
  plot.data$SampleSize,
  levels = sizes,
  labels = paste0("n = ", sizes)
)

p <- ggplot(
  plot.data,
  aes(x = Time, y = Survival, color = Method, linetype = Method)
) +
  geom_line(linewidth = 0.6, na.rm = TRUE) +
  facet_wrap(~ SampleSize, ncol = 2) +
  scale_color_manual(
    values = c(
      "True" = "black",
      "UM" = "red",
      "Lu" = "blue",
      "Zeng" = "purple",
      "ICsurv" = "darkgreen"
    )
  ) +
  scale_linetype_manual(
    values = c(
      "True" = "solid",
      "UM" = "dashed",
      "Lu" = "dotted",
      "Zeng" = "longdash",
      "ICsurv" = "dotdash"
    )
  ) +
  coord_cartesian(xlim = c(0, 5), ylim = c(0, 1)) +
  labs(
    x = "Time",
    y = "Baseline survival probability",
    color = NULL,
    linetype = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    legend.position = "bottom",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10)
  )

ggsave(
  "Figure1_survival_all_sizes.pdf",
  plot = p,
  width = 8,
  height = 6.5
)

ggsave(
  "Figure1_survival_all_sizes.png",
  plot = p,
  width = 8,
  height = 6.5,
  dpi = 600
)

print(p)
