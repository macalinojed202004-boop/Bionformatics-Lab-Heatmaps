# --- 1. SETUP: LOAD LIBRARIES ---
# (You only need to run install.packages once)
# install.packages("tidyverse")
# install.packages("jsonlite")
# if (!requireNamespace("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# BiocManager::install(c("Biostrings", "msa", "ape", "ggtree"))

# Load all required libraries
suppressPackageStartupMessages({
  library(tidyverse) # Includes ggplot2, dplyr
  library(jsonlite)
  library(Biostrings)
  library(msa)
  library(ape)
  library(ggtree)
})


# --- 2. HELPER FUNCTION: TO READ HYPHY JSON (FINAL ROBUST FIX) ---
#
# This function now does two things:
# 1. Removes the bad backticks (`) that cause parsing errors.
# 2. FORCES column names V1, V2, V3... to fix the broken headers.
#
load_hyphy_json <- function(filepath) {
  
  # Read file as text
  json_text_lines <- readLines(filepath, warn = FALSE, encoding = "UTF-8")
  json_text <- paste(json_text_lines, collapse = "")
  
  # FIX 1: Remove bad backticks (`)
  json_text_cleaned <- gsub("`", "", json_text, fixed = TRUE)
  
  # Parse the cleaned text string
  json_output <- jsonlite::fromJSON(json_text_cleaned)
  
  # Extract the data
  data <- as.data.frame(json_output$data)
  
  # --- FIX 2: FORCE V1, V2... COLUMN NAMES ---
  # We ignore the broken "headers" in the JSON file
  if (ncol(data) > 0) {
    colnames(data) <- paste0("V", 1:ncol(data))
  }
  
  # Add the site number (codon position)
  data$site <- 1:nrow(data)
  
  return(data)
}


# --- 3. H3 GENE: LOAD, PROCESS, AND PLOT ---

# --- 3a. Load H3 Data ---
# This will now create data frames with columns V1, V2... and "site"
fel_h3 <- load_hyphy_json("FEL_H3_results.json")
meme_h3 <- load_hyphy_json("MEME_H3_results.json")
fubar_h3 <- load_hyphy_json("FUBAR_H3_results.json")

# --- 3b. Process H3 Data (Using V2 for p-value and V8 for PP) ---
# We are assuming these column numbers are correct from your previous script
fel_h3_to_plot <- fel_h3 %>%
  select(site, p_value = V2) %>%  # p-value is V2
  mutate(model = "FEL (-log10(p))",
         value = -log10(p_value))

meme_h3_to_plot <- meme_h3 %>%
  select(site, p_value = V2) %>%  # p-value is V2
  mutate(model = "MEME (-log10(p))", # Episodic
         value = -log10(p_value))

fubar_h3_to_plot <- fubar_h3 %>%
  select(site, prob_positive = V8) %>% # Prob[alpha>beta] is V8
  mutate(model = "FUBAR (PP)", # Pervasive
         value = prob_positive)

# Combine all H3 data
h3_models_data <- bind_rows(fel_h3_to_plot, meme_h3_to_plot, fubar_h3_to_plot) %>%
  filter(is.finite(value))

# --- 3c. Plot H3 Heatmap ---
h3_heatmap_plot <- ggplot(h3_models_data, aes(x = site, y = model, fill = value)) +
  geom_tile(color = "white", linewidth = 0.1) +
  scale_fill_viridis_c(option = "C", direction = -1) +
  labs(
    title = "Codon Selection Pressure (H3 Gene)",
    x = "Codon Site",
    y = "Selection Model",
    fill = "Selection \nMetric"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, size = 8),
    panel.grid = element_blank()
  )

print(h3_heatmap_plot)


# --- 4. N2 GENE: LOAD, PROCESS, AND PLOT ---

# --- 4a. Load N2 Data ---
# (Remember to remove the space from "FEL_ N2_results.json" if it was a typo)
fel_n2 <- load_hyphy_json("FEL_ N2_results.json")
meme_n2 <- load_hyphy_json("MEME_N2_results.json")
fubar_n2 <- load_hyphy_json("FUBAR_N2_results.json")

# --- 4b. Process N2 Data ---
fel_n2_to_plot <- fel_n2 %>%
  select(site, p_value = V2) %>% # p-value is V2
  mutate(model = "FEL (-log10(p))",
         value = -log10(p_value))

meme_n2_to_plot <- meme_n2 %>%
  select(site, p_value = V2) %>% # p-value is V2
  mutate(model = "MEME (-log10(p))", # Episodic
         value = -log10(p_value))

fubar_n2_to_plot <- fubar_n2 %>%
  select(site, prob_positive = V8) %>% # Prob[alpha>beta] is V8
  mutate(model = "FUBAR (PP)", # Pervasive
         value = prob_positive)

# Combine all N2 data
n2_models_data <- bind_rows(fel_n2_to_plot, meme_n2_to_plot, fubar_n2_to_plot) %>%
  filter(is.finite(value))

# --- 4c. Plot N2 Heatmap ---
n2_heatmap_plot <- ggplot(n2_models_data, aes(x = site, y = model, fill = value)) +
  geom_tile(color = "white", linewidth = 0.1) +
  scale_fill_viridis_c(option = "C", direction = -1) +
  labs(
    title = "Codon Selection Pressure (N2 Gene)",
    x = "Codon Site",
    y = "Selection Model",
    fill = "Selection \nMetric"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, size = 8),
    panel.grid = element_blank()
  )

print(n2_heatmap_plot)


# --- 5. (OPTIONAL) SAVE YOUR PLOTS ---
#
# --- 5. (OPTIONAL) SAVE YOUR PLOTS ---
#
ggsave("H3_selection_heatmap.png", h3_heatmap_plot, width = 12, height = 4, dpi = 300)
ggsave("N2_selection_heatmap.png", n2_heatmap_plot, width = 12, height = 4, dpi = 300)

