# ==============================================================================
# 00_setup.R -- libraries, fonts, palette, ggplot2 theme and formatting helpers.
# Sourced by every page (hidden first chunk). Needs network access on the first
# run only, to download the Google Fonts (cached afterwards).
# ==============================================================================


# ------------------------------------------------------------------------------
# Libraries
# ------------------------------------------------------------------------------
library(kableExtra)   # Table formatting
library(knitr)        # Document rendering
library(plotly)       # Interactive chart wrapping
library(scales)       # Axis and label formatting
library(sessioninfo)  # Session provenance
library(tidyverse)    # Data manipulation and ggplot2
library(copula)       # Copula objects
library(fitdistrplus) # Marginal frequency-severity fitting, referenced for diagnostics
library(VineCopula)   # GoF diagnostics, AIC cross-check reference
library(showtext)     # Registers Google Fonts (Roboto, Space Mono) for ggplot2 rendering
library(sysfonts)     # Font lookup/download backend for showtext

# ------------------------------------------------------------------------------
# Font registration
# ------------------------------------------------------------------------------
# _brand.yml's font declarations style the HTML page only. R's graphics device
# rasterizes ggplot2 charts on its own, and a family that is not installed as a
# system font is drawn as blank text rather than falling back. Registering the
# Google Fonts through showtext makes them available to the device directly.
# font_add_google() needs network access on first run (cached afterwards); if
# the render machine is offline, drop the family arguments from theme_brand().
sysfonts::font_add_google("Roboto", family = "Roboto")
sysfonts::font_add_google("Space Mono", family = "Space Mono")
showtext::showtext_auto()
showtext::showtext_opts(dpi = 96)

# Namespace hazard: `copula` and `VineCopula` mask dplyr verbs (notably
# `select()`), so select(), filter(), rename() and mutate() are qualified as
# dplyr:: throughout this document.

# ------------------------------------------------------------------------------
# Brand colors
# ------------------------------------------------------------------------------
brand_primary   <- "#1A1A2E"
brand_secondary <- "#16213E"
brand_accent    <- "#0F3460"
brand_highlight <- "#E94560"
brand_surface   <- "#F5F5F5"
brand_text      <- "#1A1A2E"
brand_neutral   <- "#6E6E73"   # date-grey, from _brand.yml palette

# Category colors, used consistently across every chart. The four brand colors
# are not enough for five categories, and three of them are dark navy shades
# too close to tell apart in a stacked chart, so External Fraud and Clients &
# Business Practices get an amber and a sage green.
category_colors <- c(
  "Internal Fraud"                     = "#1A1A2E",
  "External Fraud"                     = "#C08A2E",
  "ICT & Business Disruption"          = "#0F3460",
  "Execution, Delivery & Process Mgmt" = "#E94560",
  "Clients & Business Practices"       = "#4C7A6B"
)

# ------------------------------------------------------------------------------
# ggplot2 theme
# ------------------------------------------------------------------------------
theme_brand <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      text             = element_text(family = "Roboto", color = brand_text),
      plot.title       = element_text(family = "Roboto", face = "bold",
                                       size = base_size + 2, color = brand_primary,
                                       margin = margin(b = 6)),
      plot.subtitle    = element_text(family = "Roboto", size = base_size - 1,
                                       color = brand_neutral,
                                       margin = margin(b = 10)),
      plot.caption     = element_text(family = "Space Mono", size = base_size - 3,
                                       color = brand_neutral, hjust = 0),
      axis.title       = element_text(family = "Roboto", size = base_size - 1,
                                       color = brand_text),
      axis.text        = element_text(family = "Roboto", size = base_size - 2,
                                       color = brand_neutral),
      panel.grid.major = element_line(color = "#E5E5E5", linewidth = 0.4),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "#FEFEFA", color = NA),
      plot.background  = element_rect(fill = "#FEFEFA", color = NA),
      legend.position  = "bottom",
      legend.title     = element_text(family = "Roboto", size = base_size - 2,
                                       face = "bold"),
      legend.text      = element_text(family = "Roboto", size = base_size - 2),
      strip.text       = element_text(family = "Roboto", face = "bold",
                                       size = base_size - 1, color = brand_primary)
    )
}

theme_set(theme_brand())

# ------------------------------------------------------------------------------
# Formatting helpers (EUR, per the series convention)
# ------------------------------------------------------------------------------
eur   <- scales::label_currency(prefix = "€", big.mark = ",", accuracy = 1)
eur_m <- function(x, digits = 1) {
  paste0("€", formatC(x / 1e6, format = "f", digits = digits, big.mark = ","), " million")
}
pct   <- function(x, digits = 1) sprintf(paste0("%.", digits, "f%%"), 100 * x)
pp    <- function(x, digits = 1) sprintf(paste0("%.", digits, "f percentage points"), 100 * x)
