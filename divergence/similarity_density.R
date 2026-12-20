library(ggplot2)


data <- read.table("GRC.nocds.above100bp.similarityabove0.6.sum", header = FALSE, col.names = c("Category", "Value"))

p <- ggplot(data, aes(x = Value, color = Category)) +
  geom_density() +
  labs(title = "GRC_noncoding_region",
       x = "Similarity",
       y = "Density") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 18),
        axis.title = element_text(size = 14),
        axis.text = element_text(size = 12),
        axis.line = element_line(color = "black"),
        axis.ticks = element_line(size = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 12)) +
  theme(
    plot.margin = margin(1, 1, 1, 3, "cm"),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

peak_values <- lapply(split(data$Value, data$Category), function(x) {
  density_obj <- density(x)
  peak <- density_obj$x[which.max(density_obj$y)]
  return(peak)
})

line_colors <- scales::hue_pal()(length(peak_values))

for (i in 1:length(peak_values)) {
  p <- p + geom_vline(xintercept = peak_values[[i]], linetype = "dashed", color = line_colors[i])
}

ggsave("GRC_noncoding_density_plot.pdf", plot = p, device = "pdf", width = 12, height = 6)
