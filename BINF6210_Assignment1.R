## BINF*6210: Assignment 1----
## Student Name: Cyrus Akbarally
## Student Number: 1099054

############################################################### .
# Analysis of Plasmodium Biodiversity Patterns and Associated Changes in Risk levels
#
# Author: Cyrus Akbarally - 1099054
# Collaborators: Mahnoor Nizamani - 1178528
# 2025-11-13
# Data Source: BOLD Systems (www.boldsystems.org)
############################################################### .


#----- Packages Used ------.

library(tidyverse)
library(viridis)
library(vegan)
library(dplyr)
library(ggplot2)
library(MASS)
conflicted::conflicts_prefer(dplyr::select())

#----- Load Data ------

# Data acquired from BOLD Systems API

Plasmodium <- read_tsv("http://www.boldsystems.org/index.php/API_Public/combined?taxon=Plasmodium&format=tsv")
write_tsv(Plasmodium, "Plasmodium_BOLD_data.tsv")

df_Plasmodium <- read_tsv("Plasmodium_BOLD_data.tsv") %>%
  filter(!is.na(species_name), !is.na(lat), !is.na(lon), !is.na(bin_uri))
View(df_Plasmodium)


# Dataset Dimension Summary after filtering.
cat("Rows:", nrow(df_Plasmodium), "\n")
# Rows: 1351
cat("Columns:", ncol(df_Plasmodium), "\n\n")
# Columns: 80

# Summary of key variables
cat("Unique BINs:", n_distinct(df_Plasmodium$bin_uri, na.rm = TRUE), "\n")
# Unique BINs: 70
cat("Unique species:", n_distinct(df_Plasmodium$species_name, na.rm = TRUE), "\n")
# Unique species: 100
cat("Unique countries:", n_distinct(df_Plasmodium$country, na.rm = TRUE), "\n")
# Unique countries: 42
cat("Records with unique latitude data:", n_distinct(df_Plasmodium$lat, na.rm = TRUE), "\n")
# Records with latitude data: 49
cat("Records with unique longitude data:", n_distinct(df_Plasmodium$lon, na.rm = TRUE), "\n")
# Records with longitude data: 49

## Research Question----

## How does geographical location, affect the number of recorded Barcode Index Numbers (BINs) for different species in the Plasmodium genus and, in turn, the human risk of contracting malaria?

## Analysis 1----
## What does the distribution of Plasmodium BINs look like across varying geographical latitudes?


## The goal was to evaluate the latitudinal range(s) containing the most species. This will help to understand the type of general climate and conditions that most Plasmodium species are best adapted to for survival.


## Figure 1: The following histogram illustrates the number of all Plasmodium BINs across different ranges of latitudes, with a bin width of 5 degrees. The data was used in order to evaluate the most ideal latitudinal ranges for the Plasmodium genus as a whole.

set.seed(123)  # For reproducibility

Lat.Bin.df <- df_Plasmodium %>%
  filter(!is.na(lat), !is.na(bin_uri))


# Summary of Lat.Bin. df variables
cat("Records with latitude:", nrow(Lat.Bin.df), "\n")
# Records with latitude: 1351
cat("Latitude range:", round(min(Lat.Bin.df$lat)), "-",
  round(max(Lat.Bin.df$lat)), "degrees\n")
# Latitude range: -26 - 51 degrees


# Create the 5 degree incremental bins for latitude.
Lat.Bin.df <- Lat.Bin.df %>%
  mutate(lat_bin = cut(lat,
    breaks = seq(floor(min(lat) / 5) * 5,
      ceiling(max(lat) / 5) * 5,
      by = 5),
    include.lowest = TRUE))


# Count # of Uris(records) in each lat bin
lat_counts <- Lat.Bin.df %>%
  group_by(lat_bin) %>%
  summarise(n_records = n(), .groups = "drop") %>%
  mutate(lat_label = gsub(",", "-", lat_bin), # this line replace comma with dash
    lat_label = factor(lat_label, levels = gsub(",", "-", levels(lat_bin)))) # this one is needed to keep the correct order.


# Graph Latitudinal Pattern using ggplot.

ggplot(lat_counts, aes(x = lat_label, y = n_records, group = 1)) +
  geom_bar(stat = "identity", fill = "orange") +
  geom_text(aes(label = n_records), vjust = -0.5, size = 2.5, alpha = 0.5) +
  labs(x = "Latitude (degrees)",
    y = "Number of Records",
    title = "Distribution of Plasmodium Records Across Latitude",
    subtitle = "Record counts across 5-degree latitude bins") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10))


## Analysis 2----
## Where are some of the other geographical ranges that clinically relevant Plasmodium species have spread to (ex. mosquito transmission)? How far has their dispersion spanned?


## This analysis focused on the five clinically relevant Plasmodium species, as identified by WHO, so a new, further filtered dataframe has been created, which only consisted of species name, latitude, and longitude.
## https://www.who.int/news-room/fact-sheets/detail/malaria

# Some Plasmodium vivax species are listed as Plasmodium cf. vivax, remove the cf so they can be combined and used in the analysis as.
df_Plasmodium <- df_Plasmodium %>%
  mutate(species_name = ifelse(species_name == "Plasmodium cf. vivax",
    "Plasmodium vivax",
    species_name))

# Create the 5 species' dispersion dataframe.
df_Plasmodium_dispersion2 <- df_Plasmodium %>%
  filter(species_name %in% c("Plasmodium falciparum",
    "Plasmodium vivax",
    "Plasmodium malariae",
    "Plasmodium ovale",
    "Plasmodium knowlesi")) %>%
  dplyr::select(species_name, lon, lat)

# Summary of variables.
cat("Records of the 5 species:", nrow(df_Plasmodium_dispersion2), "\n")
# Records with latitude: 1133
cat("Latitude ranges of the 5 species:", round(min(df_Plasmodium_dispersion2$lat)), "-",
  round(max(df_Plasmodium_dispersion2$lat)), "degrees\n")
# Latitude range: -19 - 39 degrees
cat("Longitude ranges of the 5 species:", round(min(df_Plasmodium_dispersion2$lon)), "-",
  round(max(df_Plasmodium_dispersion2$lon)), "degrees\n")
# Longitude ranges of the 5 species: -89 - 167 degrees

# Gives us some interesting insight on the latitude ranges of the 5 higher risk species! They seem to span a smaller range than the others (-19, - 39 vs -26 - 51)


# Calculate counts for each unique combination of lat long and species to create the points that will be adjusted based on number of duplicates.

df_Plasmodium_counts <- df_Plasmodium_dispersion %>%
  group_by(lat, lon, species_name) %>%
  summarise(n_records = n(), .groups = "drop") %>%
  arrange(desc(n_records))  # This line sorts so largest are plotted first.


# Figure 2: To visualize the dispersion and observe densities of data point clusters, a scatterplot was constructed, plotting latitude and longitude of the relevant BINs with points of varying sizes representing the number of records with identical longitude and latitude data.


ggplot(data = df_Plasmodium_counts, aes(x = lon, y = lat, colour = species_name)) +
  geom_point(aes(size = n_records), alpha = 0.6) + # alpha is for transparency
  scale_size_continuous(
    name = "Number of Records",
    breaks = c(25, 50, 75, 100),  # sizes for number of records reference in legend
    range = c(2, 12)) +  # size range on plot, had to adjust this as the points were showing up really small
  scale_colour_manual(name = "Species Name",
    values = c("Plasmodium falciparum" = "#D81B60",
      "Plasmodium vivax" = "#1E88E5",
      "Plasmodium malariae" = "#004D40",
      "Plasmodium ovale" = "purple",
      "Plasmodium knowlesi" = "#FFC107")) +
  labs(title = "Dispersion of Clinically Relevant Plasmodium BINs Across Geographic Regions",
    x = "Longitude (degrees)",
    y = "Latitude (degrees)") +
  theme_minimal()


## Analysis 3----
## What does the distribution of risk level associated with plasmodium across different countries look like based on the WHO's risk assessment?


## All Plasmodium species BINs were first classified ordinally into appropriate risk categories. The two deadliest species of Plasmodium according to WHO were classified as "High" risk; the other three clinically relevant species were "Moderate" risk; and all other species were "Low" risk.
## https://www.geeksforgeeks.org/r-language/adding-new-column-with-conditional-values-using-ifelse-in-r/

# Use dyplr's case_when() function instead of the ifelse function, and tidyverse pipes to create species risk level dataframe.
df_Plasmodium <- df_Plasmodium %>%
  mutate(risk = case_when(
    species_name %in% c("Plasmodium falciparum", "Plasmodium vivax", "Plasmodium cf. vivax") ~ "High",
    species_name %in% c("Plasmodium malariae", "Plasmodium ovale", "Plasmodium knowlesi") ~ "Moderate",
    TRUE ~ "Low"),
  risk = factor(risk, levels = c("Low", "Moderate", "High"), ordered = TRUE))

# test dataframe
df_Plasmodium_risk_test <- df_Plasmodium %>%
  dplyr::select(species_name, risk, lon, lat)


# Countries with highest proportion of high-risk records
country_risk_profile <- df_Plasmodium %>%
  filter(!is.na(country), !is.na(risk)) %>%
  group_by(country) %>%
  summarise(
    total_records = n(),
    high_risk_count = sum(risk == "High"),
    moderate_risk_count = sum(risk == "Moderate"),
    low_risk_count = sum(risk == "Low"),
    percent_high = round((high_risk_count / total_records) * 100, 1),
    .groups = "drop"
  ) %>%
  filter(total_records >= 5) %>%  # Minimum sample size
  arrange(desc(percent_high))

# Visualize top countries
top_risk_countries <- country_risk_profile %>% head(15)

ggplot(top_risk_countries, aes(x = reorder(country, percent_high), y = percent_high)) +
  geom_col(aes(fill = percent_high)) +
  geom_text(aes(label = paste0(percent_high, "%")), hjust = -0.2, size = 3) +
  scale_fill_gradient(low = "orange", high = "darkred") +
  coord_flip() +
  labs(
    title = "Countries with Highest Proportion of High-Risk Malaria Species",
    x = "Country",
    y = "Percentage of High-Risk Records (%)",
    fill = "% High Risk"
  ) +
  theme_minimal()


# this gives a great visual for all the very high risk countries!


# Geographically mapped risk levels as points (sorry if this one feels a little too similar to analysis 2)


# Map risk levels geographically
ggplot(df_Plasmodium, aes(x = lon, y = lat, color = risk)) +
  geom_point(alpha = 0.6, size = 2) +
  scale_color_manual(values = c("Low" = "green", "Moderate" = "orange", "High" = "red")) +
  labs(
    title = "Geographic Distribution of Malaria Risk Levels",
    x = "Longitude",
    y = "Latitude",
    color = "Risk Level"
  ) +
  theme_minimal()
