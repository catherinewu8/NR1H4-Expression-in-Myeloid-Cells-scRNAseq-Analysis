############################
#--- Set up environment ---#
############################
library(tidyverse)

###################
#--- Load data ---#
###################
df <- read_delim("NR1H4_Expression_Res_0.05.txt")

##############################
#--- Plot gene expression ---#
##############################

# Calculate significance between ICB response groups in clusters 0, 2, 4, 6

wilcox.test(
  NR1H4 ~ ICB, 
  data = df %>%
    filter(
      Cluster %in% c(0, 2, 4, 6),
      ICB %in% c("Responder", "Non-Responder")
    )
)

# Plot NR1H4 Expression and ICB response groups in Myeloid cells
plot_mye <- ggplot(
  df %>% filter(
    Cluster %in% c(0, 2, 4, 6),
    ICB %in% c("Responder", "Non-Responder")
  ),
  aes(
    x = factor(ICB, levels = c("Responder", "Non-Responder")),
    y = NR1H4, 
    fill = ICB
  )
) +
  geom_violin(
    position = position_dodge(width = 0.9),
    trim = FALSE,
    scale = "width"
  ) +
  geom_jitter(
    width = 0.15,
    height = 0,
    size = 1,
    alpha = 0.5
  ) +
  stat_summary(
    aes(group = ICB),
    fun = mean,
    geom = "point",
    shape = 95,
    size = 8,
    position = position_dodge(width = 0.9)
  )+
  annotate(
    "text",
    x = 2,
    y = 3.5,
    label = "***",
    size = 8
  )+
  labs(
    x = "ICB Response",
    y = "NR1H4 Expression",
    title = paste0("NR1H4 Expression and ICB Response in Myeloid Cells")
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(
      hjust = 0.5, 
      face = "bold", 
      margin = margin(b = 20)
    )
  )
plot_mye

plot_mye <- plot_mye +
  geom_text(
    data = data.frame(
      x = 1,
      y = Inf,
      significance = "p < 0.001"
    ),
    aes(
      x = x,
      y = y,
      label = "*",
      color = significance
    ),
    inherit.aes = FALSE,
    alpha = 0
  ) +
  scale_color_manual(
    name = "Significance",
    values = c("p < 0.001" = "black")
  ) +
  guides(
    color = guide_legend(
      override.aes = list(
        alpha = 1,
        label = "***",
        size = 6
      )
    )
  )
plot_mye

# Calculate significance between ICB response groups in neutrophil cells (Cluster 0)

wilcox.test(
  NR1H4 ~ ICB, 
  data = df %>%
    filter(
      Cluster == 0,
      ICB %in% c("Responder", "Non-Responder")
    )
)

# Plot NR1H4 Expression and ICB response groups in neutrophil cells (Cluster 0)

plot_n <- ggplot(
  df %>% filter(
    Cluster == 0,
    ICB %in% c("Responder", "Non-Responder")
  ),
  aes(
    x = factor(ICB, levels = c("Responder", "Non-Responder")),
    y = NR1H4, 
    fill = ICB
  )
) +
  geom_violin(
    position = position_dodge(width = 0.9),
    trim = FALSE,
    scale = "width"
  ) +
  geom_jitter(
    width = 0.15,
    height = 0,
    size = 1,
    alpha = 0.5
  ) +
  stat_summary(
    aes(group = ICB),
    fun = mean,
    geom = "point",
    shape = 95,
    size = 8,
    position = position_dodge(width = 0.9)
  )+
  annotate(
    "text",
    x = 2,
    y = 3,
    label = "**",
    size = 8
  )+
  labs(
    x = "ICB Response",
    y = "NR1H4 Expression",
    title = paste0("NR1H4 Expression and ICB Response in S100A8 and S100A9 Expressing Cells")
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(
      hjust = 0.5, 
      face = "bold", 
      margin = margin(b = 20)
    )
  )
plot_n

plot_n <- plot_n +
  geom_text(
    data = data.frame(
      x = 1,
      y = Inf,
      significance = "p < 0.01"
    ),
    aes(
      x = x,
      y = y,
      label = "*",
      color = significance
    ),
    inherit.aes = FALSE,
    alpha = 0
  ) +
  scale_color_manual(
    name = "Significance",
    values = c("p < 0.01" = "black")
  ) +
  guides(
    color = guide_legend(
      override.aes = list(
        alpha = 1,
        label = "**",
        size = 6
      )
    )
  )
plot_n
