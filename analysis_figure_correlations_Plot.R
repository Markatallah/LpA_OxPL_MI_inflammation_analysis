library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(rlang)

## ---------------------------------------------------------
## 1. Load data
## ---------------------------------------------------------


data_file <- "Myocardial_inflammation_data.xlsx"

dat <- read_excel(data_file, sheet = "Sheet1")

## ---------------------------------------------------------
## 2. Compute Spearman correlations
## ---------------------------------------------------------

cor_pairs <- tibble::tribble(
  ~name,                        ~xvar,                   ~yvar,
  "Lp(a) vs SUVtotal",          "Change in Lpa",         "Change in SUVtotal",
  "Lp(a) vs hsCRP",             "Change in Lpa",         "Change in hsCRP",
  "OxPL-apoB vs SUVtotal",      "Change in OxPL-apoB",   "Change in SUVtotal",
  "OxPL-apoB vs hsCRP",         "Change in OxPL-apoB",   "Change in hsCRP",
  "OxPL-apo(a) vs SUVtotal",    "Change in OxPL-apo(a)", "Change in SUVtotal",
  "OxPL-apo(a) vs hsCRP",       "Change in OxPL-apo(a)", "Change in hsCRP",
  "SUVtotal vs hsCRP",          "Change in hsCRP",       "Change in SUVtotal",
  "SUVtotal vs IL-6",           "Change in IL_6",        "Change in SUVtotal"
)

cor_results <- cor_pairs %>%
  rowwise() %>%
  mutate(
    tmp = list(
      dat %>%
        select(all_of(c(xvar, yvar))) %>%
        drop_na()
    ),
    test = list(cor.test(tmp[[xvar]], tmp[[yvar]], method = "spearman")),
    r    = test$estimate[[1]],
    p    = test$p.value
  ) %>%
  ungroup() %>%
  select(name, r, p)

print(cor_results)

## ---------------------------------------------------------
## 3. Function to generate correlation panels
## ---------------------------------------------------------

make_panel <- function(df, xvar, yvar, xlab, ylab,
                       line_col = "black",
                       x_min = NULL, x_max = NULL) {
  
  tmp <- df %>%
    select(all_of(c(xvar, yvar))) %>%
    drop_na()
  
  ct <- cor.test(tmp[[xvar]], tmp[[yvar]], method = "spearman")
  
  r_txt <- round(ct$estimate, 2)
  p_txt <- ifelse(ct$p.value < 0.001,
                  "< 0.001",
                  paste0("= ", signif(ct$p.value, 2)))
  
  label_text <- paste0("r = ", r_txt, ", p ", p_txt)
  
  x_range <- range(tmp[[xvar]], na.rm = TRUE)
  y_range <- range(tmp[[yvar]], na.rm = TRUE)
  
  g <- ggplot(tmp, aes(x = .data[[xvar]], y = .data[[yvar]])) +
    geom_point(size = 2, alpha = 0.85) +
    geom_smooth(method = "lm", se = TRUE, color = line_col) +
    annotate("text",
             x = x_range[1] + 0.8 * diff(x_range),
             y = y_range[1] + 0.1 * diff(y_range),
             label = label_text,
             size = 5,
             hjust = 1) +
    labs(x = xlab, y = ylab) +
    theme_bw(base_size = 14) +
    theme(panel.grid = element_blank())
  
  if (!is.null(x_min) || !is.null(x_max)) {
    g <- g + coord_cartesian(xlim = c(x_min, x_max))
  }
  
  return(g)
}

## ---------------------------------------------------------
## 4. Generate panels
## ---------------------------------------------------------

p_lpa_suv <- make_panel(dat, "Change in Lpa", "Change in SUVtotal",
                        "Change in Lp(a) (nmol/L)", "Change in SUVtotal",
                        "red", -20, 320)

p_lpa_hs <- make_panel(dat, "Change in Lpa", "Change in hsCRP",
                       "Change in Lp(a) (nmol/L)", "Change in hsCRP (mg/L)",
                       "red", -20, 320)

p_oxpb_suv <- make_panel(dat, "Change in OxPL-apoB", "Change in SUVtotal",
                         "Change in OxPL-apoB (nmol/L)", "Change in SUVtotal",
                         "blue")

p_oxpb_hs <- make_panel(dat, "Change in OxPL-apoB", "Change in hsCRP",
                        "Change in OxPL-apoB (nmol/L)", "Change in hsCRP (mg/L)",
                        "blue")

p_oxpa_suv <- make_panel(dat, "Change in OxPL-apo(a)", "Change in SUVtotal",
                         "Change in OxPL-apo(a) (nmol/L)", "Change in SUVtotal",
                         "darkgreen")

p_oxpa_hs <- make_panel(dat, "Change in OxPL-apo(a)", "Change in hsCRP",
                        "Change in OxPL-apo(a) (nmol/L)", "Change in hsCRP (mg/L)",
                        "darkgreen")

p_suv_hs <- make_panel(dat, "Change in hsCRP", "Change in SUVtotal",
                       "Change in hsCRP (mg/L)", "Change in SUVtotal",
                       "black")

p_suv_il6 <- make_panel(dat, "Change in IL_6", "Change in SUVtotal",
                        "Change in IL-6 (pg/mL)", "Change in SUVtotal",
                        "black")

## ---------------------------------------------------------
## 5. Assemble multi-panel figure
## ---------------------------------------------------------

row1 <- plot_grid(p_lpa_suv, p_lpa_hs, labels = c("A", "B"))
row2 <- plot_grid(p_oxpb_suv, p_oxpb_hs, labels = c("C", "D"))
row3 <- plot_grid(p_oxpa_suv, p_oxpa_hs, labels = c("E", "F"))
row4 <- plot_grid(p_suv_hs, p_suv_il6, labels = c("G", "H"))

fig_final <- plot_grid(row1, row2, row3, row4, ncol = 1)

print(fig_final)

## ---------------------------------------------------------
## 6. Save figure
## ---------------------------------------------------------

ggsave(
  filename = "Figure_correlations.tiff",
  plot = fig_final,
  width = 12,
  height = 14,
  dpi = 600,
  compression = "lzw"
)

## ---------------------------------------------------------
## 7. Session info (reproducibility)
## ---------------------------------------------------------

sessionInfo()