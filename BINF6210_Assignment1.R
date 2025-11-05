## BINF*6210: Assignment 1----
## Student Name: Cyrus Akbarally
## Student Number: 1099054

library(tidyverse)
library(viridis)
library(vegan)
library(dplyr)
library(ggplot2)
library(MASS)

Plasmodium <- read_tsv("http://www.boldsystems.org/index.php/API_Public/combined?taxon=Plasmodium&format=tsv")
View(Plasmodium)

write_tsv(Plasmodium, "Plasmodium_BOLD_data.tsv")

df_Plasmodium <- read_tsv("../data/Plasmodium_BOLD_data.tsv") %>%
  filter(!is.na(species_name) & !is.na(lat) & !is.na(lon))
View(df_Plasmodium)



## Research Question----

## How does geographical location, as defined by latitude, affect the number of recorded Barcode Index Numbers (BINs) for different species in the Plasmodium genus and, in turn, the human risk of contracting malaria?



## Analysis 1----
## Which geographical latitudes are the majority of all Plasmodium BINs distributed?


## The goal was to see how the known BINs for Plasmodium are distributed geographically, to evaluate the latitudinal range(s) containing the most species. This will help to understand to establish the type of general climate and conditions that most Plasmodium species are best adapted to for survival.


## Figure 1: The following histogram illustrated the number of all Plasmodium BINs across different ranges of latitudes, with a bin width of about 5 degrees. The unfiltered data was used in order to evaluate the most ideal climate and conditions for the Plasmodium genus as a whole.

hist(df_Plasmodium$lat, col = "orange", main = "Distribution of Plasmodium BINs Across Latitude", xlab = "Latitude (degrees)", ylab = "Number of BINs")



## Analysis 2----
## Where are some of the other geographical ranges that clinically relevant Plasmodium species have spread to (ex. mosquito transmission)? How far has their dispersion spanned?


## This analysis focused on the five clinically relevant Plasmodium species, as identified by WHO, so a new, further filtered dataframe has been created, which only consisted of species name, latitude, and longitude.
## https://www.who.int/news-room/fact-sheets/detail/malaria

df_Plasmodium_clinical <- filter(df_Plasmodium, species_name == "Plasmodium falciparum" | species_name == "Plasmodium vivax" | species_name == "Plasmodium malariae" | species_name == "Plasmodium ovale" | species_name == "Plasmodium knowlesi")
View(df_Plasmodium_clinical)
df_Plasmodium_dispersion <- df_Plasmodium_clinical[, c("species_name", "lon", "lat")]
View(df_Plasmodium_dispersion)


# Figure 2: To visualize the dispersion and observe densities of data point clusters, a scatterplot was constructed, plotting latitude and longitude of the relevant BINs.  Jitter was introduced to the data points, since many of them were identical and shared species name, latitude, and longitude with each other.  This kept several data points from directly overlapping with each other so the densities of the dispersions were clearer.
## https://ggplot2.tidyverse.org/reference/geom_jitter.html

ggplot(data = df_Plasmodium_dispersion) +
  geom_jitter(mapping = aes(x = lon, y = lat, colour = species_name), width = 8, height = 8) +
  labs(title = "Dispersion of Clinically Relevant Plasmodium BINs Across Geographic Regions", x = "Longitude (degrees)", y = "Latitude (degrees)", colour = "Species Name")



## Analysis 3----
## Is the relationship between the frequency of BINs and the risk level for malaria statistically significant?

## Is it possible to know for certain that a high number of BINs always leads to a higher risk of contracting malaria in a geographical location? To test this relationship, using the MASS package, all Plasmodium species BINs were first classified ordinally into appropriate risk categories. The two deadliest species of Plasmodium according to WHO were classified as "High" risk; the other three clinically relevant species were "Moderate" risk; and all other species were "Low" risk.
## https://www.geeksforgeeks.org/r-language/adding-new-column-with-conditional-values-using-ifelse-in-r/

df_Plasmodium$risk <- ifelse(df_Plasmodium$species_name == "Plasmodium falciparum" | df_Plasmodium$species_name == "Plasmodium vivax", "High", ifelse(df_Plasmodium$species_name == "Plasmodium malariae" | df_Plasmodium$species_name == "Plasmodium ovale" | df_Plasmodium$species_name == "Plasmodium knowlesi", "Moderate", "Low"))

df_Plasmodium$risk <- ordered(df_Plasmodium$risk, levels = c("Low", "Moderate", "High"))

df_Plasmodium_risk_test <- df_Plasmodium[, c("species_name", "risk", "lon", "lat")]
View(df_Plasmodium_risk_test)


## An ordinal logistic regression statistical test was run, using a general linear model, in order to test for a significant relationship between number of Plasmodium BINs (represented as the frequencies of the different combinations of lat + lon), and the likelihood of contracting malaria in a geographical region.  The odds ratio was also calculated to evaluate the odds of this event occurring, given the predictor variable(s).
##https://www.rdocumentation.org/packages/MASS/versions/7.3-65/topics/polr

malaria_prob <- polr(risk ~ lon + lat, data = df_Plasmodium_risk_test)
summary(malaria_prob)

exp(coef(malaria_prob))