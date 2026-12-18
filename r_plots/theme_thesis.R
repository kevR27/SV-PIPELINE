library(ggplot2)

theme_thesis <- function(base_size = 11) {
  theme_minimal(base_size = base_size, base_family = "sans") +
    theme(
      text = element_text(colour = "#263746"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.3, colour = "#E6EBF0"),
      axis.title = element_text(colour = "#263746"),
      axis.text = element_text(colour = "#44515E"),
      axis.line = element_line(linewidth = 0.35, colour = "#ACB5BF"),
      plot.title = element_text(face = "bold", size = base_size + 2),
      plot.subtitle = element_text(size = base_size, colour = "#44515E"),
      legend.position = "right",
      strip.background = element_rect(fill = "#EDF2F6", colour = NA),
      strip.text = element_text(face = "bold"),
      plot.margin = margin(12, 14, 12, 14),
      plot.background = element_rect(fill = "white", colour = NA)
    )
}
