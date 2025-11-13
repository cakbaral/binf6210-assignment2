## BINF*6210: Assignment 1----
## Student Name: Cyrus Akbarally
## Student Number: 1099054

library(tidyverse)
library(viridis)
library(vegan)
library(dplyr)
library(ggplot2)
library(MASS)

# throughout my edits I used the dplyr select function, so I would have added conflicted::conflicts_prefer(dplyr::select()), but I didn't want to add that here in case you used a different package's select function in your analyses. Instead i specified dplyr select when needed.

Plasmodium <- read_tsv("http://www.boldsystems.org/index.php/API_Public/combined?taxon=Plasmodium&format=tsv")
View(Plasmodium)

write_tsv(Plasmodium, "Plasmodium_BOLD_data.tsv")

df_Plasmodium <- read_tsv("Plasmodium_BOLD_data.tsv") %>%
  filter(!is.na(species_name) & !is.na(lat) & !is.na(lon))
View(df_Plasmodium)



## Edit 1----
# in the original, Write_tsv writes to current working directory. while ../data/ tries to read from a data folder that is one level up from the current directory. the binf6210-assignment2 directory, when forked through github, does not have /data but simply Plasmodium_BOLD_data.tsv, so I think ../data/ actually might be not necessary! but im not sure if thats because of the working directory that its in on my end.

# Also, adding data summary step after major changes to the data being used might be helpful for reproduceability

# Like checking dataset dimensions after filtering.
cat("Rows:", nrow(df_Plasmodium), "\n")
# Rows: 1445
cat("Columns:", ncol(df_Plasmodium), "\n\n")
# Columns: 80


## Research Question----

## How does geographical location, as defined by latitude, affect the number of recorded Barcode Index Numbers (BINs) for different species in the Plasmodium genus and, in turn, the human risk of contracting malaria?

## Analysis 1----
## Which geographical latitudes are the majority of all Plasmodium BINs distributed?


## The goal was to see how the known BINs for Plasmodium are distributed geographically, to evaluate the latitudinal range(s) containing the most species. This will help to understand to establish the type of general climate and conditions that most Plasmodium species are best adapted to for survival.


## Figure 1: The following histogram illustrated the number of all Plasmodium BINs across different ranges of latitudes, with a bin width of about 5 degrees. The unfiltered data was used in order to evaluate the most ideal climate and conditions for the Plasmodium genus as a whole.

hist(df_Plasmodium$lat, col = "orange", main = "Distribution of Plasmodium BINs Across Latitude", xlab = "Latitude (degrees)", ylab = "Number of BINs")


## Edit 2-----
# Maybe we could try using ggplot and separating the bars in the graph with labeled increments like 1-5 degrees, 5-10 degrees, etc. just to try and make it a little clearer.

# starting by creating a dataframe of just bin uris and latitude values to get the incremental "bins" from later.

Lat.Bin.df <- df_Plasmodium %>%
  filter(!is.na(lat))

# We could add another few summary lines for this data frame too! I'm not sure if its necessary but its nice to know how many latitude values you had so I can compare to how many I have to ensure I'm using the right, and properly filtered, data.

cat("Records with latitude:", nrow(Lat.Bin.df), "\n")
# Records with latitude: 1445
cat("Latitude range:", round(min(Lat.Bin.df$lat)), "-",
  round(max(Lat.Bin.df$lat)), "degrees\n")
# Latitude range: -26 - 51 degrees

# we can use this to create the 5 degree incremental bins for latitude.

Lat.Bin.df <- Lat.Bin.df %>%
  mutate(lat_bin = cut(lat,
    breaks = seq(floor(min(lat) / 5) * 5,
      ceiling(max(lat) / 5) * 5,
      by = 5),
    include.lowest = TRUE))

# and this to count the # of Uris(records) in each lat bin
lat_counts <- Lat.Bin.df %>%
  group_by(lat_bin) %>%
  summarise(n_records = n(), .groups = "drop") %>%
  mutate(lat_label = gsub(",", "-", lat_bin), # this line replace comma with dash
    lat_label = factor(lat_label, levels = gsub(",", "-", levels(lat_bin)))) # and this one is needed to keep the correct order. (I'm not even sure why it puts them in all out of order without it but this is the only way i could get it to work)


# graph Latitudinal Pattern using ggplot, I like the look of it and i feel like it gives you more control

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

# the final graph is almost exactly the same as your original, with just some changes to make it a little more visually pleasing :).


## Analysis 2----
## Where are some of the other geographical ranges that clinically relevant Plasmodium species have spread to (ex. mosquito transmission)? How far has their dispersion spanned?


## This analysis focused on the five clinically relevant Plasmodium species, as identified by WHO, so a new, further filtered dataframe has been created, which only consisted of species name, latitude, and longitude.
## https://www.who.int/news-room/fact-sheets/detail/malaria


df_Plasmodium_clinical <- filter(df_Plasmodium, species_name == "Plasmodium falciparum" | species_name == "Plasmodium vivax" | species_name == "Plasmodium malariae" | species_name == "Plasmodium ovale" | species_name == "Plasmodium knowlesi")
View(df_Plasmodium_clinical)
df_Plasmodium_dispersion <- df_Plasmodium_clinical[, c("species_name", "lon", "lat")]
View(df_Plasmodium_dispersion)

# Figure 2: To visualize the dispersion and observe densities of data point clusters, a scatterplot was constructed, plotting latitude and longitude of the relevant BINs. Jitter was introduced to the data points, since many of them were identical and shared species name, latitude, and longitude with each other.  This kept several data points from directly overlapping with each other so the densities of the dispersions were clearer.
## https://ggplot2.tidyverse.org/reference/geom_jitter.html

ggplot(data = df_Plasmodium_dispersion) +
  geom_jitter(mapping = aes(x = lon, y = lat, colour = species_name), width = 8, height = 8) +
  labs(title = "Dispersion of Clinically Relevant Plasmodium BINs Across Geographic Regions", x = "Longitude (degrees)", y = "Latitude (degrees)", colour = "Species Name")


## Edit 3 ----

# I noticed that some of the Plasmodium vivax species were listed as Plasmodium cf. vivax (cf meaning uncertainty in identification/declaration of species id i think?) so I removed the cf so they could be used in the analysis. this didnt effect the graph but i thought it might be important.

df_Plasmodium <- df_Plasmodium %>%
  mutate(species_name = ifelse(species_name == "Plasmodium cf. vivax",
    "Plasmodium vivax",
    species_name))

# To condense the code a bit and make it easier to follow, we can use tidyverse pipes and filter and select functions, along with %in% instead of the "==". This is not necessary but it creates 1 dataframe in one go rather than having to make df to filter rows and one to select columns.


df_Plasmodium_dispersion2 <- df_Plasmodium %>%
  filter(species_name %in% c("Plasmodium falciparum",
    "Plasmodium vivax",
    "Plasmodium malariae",
    "Plasmodium ovale",
    "Plasmodium knowlesi")) %>%
  dplyr::select(species_name, lon, lat)


# and we could do a quick summary again too
cat("Records of the 5 species:", nrow(df_Plasmodium_dispersion2), "\n")
# Records with latitude: 1133
cat("Latitude ranges of the 5 species:", round(min(df_Plasmodium_dispersion2$lat)), "-",
  round(max(df_Plasmodium_dispersion2$lat)), "degrees\n")
# Latitude range: -19 - 39 degrees
cat("Longitude ranges of the 5 species:", round(min(df_Plasmodium_dispersion2$lon)), "-",
  round(max(df_Plasmodium_dispersion2$lon)), "degrees\n")
# Longitude ranges of the 5 species: -89 - 167 degrees


# this also gives us some interesting insight on the latitude ranges of the 5 higher risk species! its intersting to see that they seem to span a smaller range than others (-19, - 39 vs -26 - 51)

# instead of adding jitter, I thought maybe we could make points that represented several records with identical lat, long, & species name larger or darker in colour! It definitely gives a slightly different effect so if this is not what you were going for I completely understand. I just feel as though it might help reduce some confusion for someone who doesnt quite understand jitter.

# first need to calculate counts for each unique combination of lat long and species to create the points that will be adjusted based on number of duplicates.

df_Plasmodium_counts <- df_Plasmodium_dispersion %>%
  group_by(lat, lon, species_name) %>%
  summarise(n_records = n(), .groups = "drop") %>%
  arrange(desc(n_records))  # this line sorts so largest are plotted first, without it some of the smaller points were being hidden under the larger ones and I didn't notice until I added transparency later


# I had to plot with custom colors as the original ones blended in together a little too much. I tried to use the colour blind safe ones but I'm not sure if they really work.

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


# this may not look as nice, and its a little more complicated, code length-wise, but i feel as though it helps emphasize that some species are actually coming from identical lat and long values. it also ensures that the graph looks the same every single time, as the jitter added previously resulted in a slightly different graph each time it was run.



## Analysis 3----
## Is the relationship between the frequency of BINs and the risk level for malaria statistically significant?


## Is it possible to know for certain that a high number of BINs always leads to a higher risk of contracting malaria in a geographical location? To test this relationship, using the MASS package, all Plasmodium species BINs were first classified ordinally into appropriate risk categories. The two deadliest species of Plasmodium according to WHO were classified as "High" risk; the other three clinically relevant species were "Moderate" risk; and all other species were "Low" risk.
## https://www.geeksforgeeks.org/r-language/adding-new-column-with-conditional-values-using-ifelse-in-r/


df_Plasmodium$risk <- ifelse(df_Plasmodium$species_name == "Plasmodium falciparum" | df_Plasmodium$species_name == "Plasmodium vivax", "High", ifelse(df_Plasmodium$species_name == "Plasmodium malariae" | df_Plasmodium$species_name == "Plasmodium ovale" | df_Plasmodium$species_name == "Plasmodium knowlesi", "Moderate", "Low"))

df_Plasmodium$risk <- ordered(df_Plasmodium$risk, levels = c("Low", "Moderate", "High"))

df_Plasmodium_risk_test <- df_Plasmodium[, c("species_name", "risk", "lon", "lat")]
View(df_Plasmodium_risk_test)


## An ordinal logistic regression statistical test was run, using a general linear model, in order to test for a significant relationship between number of Plasmodium BINs (represented as the frequencies of the different combinations of lat + lon), and the likelihood of contracting malaria in a geographical region.  The odds ratio was also calculated to evaluate the odds of this event occurring, given the predictor variable(s).
## https://www.rdocumentation.org/packages/MASS/versions/7.3-65/topics/polr


malaria_prob <- polr(risk ~ lon + lat, data = df_Plasmodium_risk_test)
summary(malaria_prob)

exp(coef(malaria_prob))

## Edit 4 ----

# here I used dyplr's case_when() function instead of the ifelse function and tidyverse pipes again to make the code a little easier to follow (i like it like this but its just personal preference :) )

df_Plasmodium <- df_Plasmodium %>%
  mutate(risk = case_when(
    species_name %in% c("Plasmodium falciparum", "Plasmodium vivax", "Plasmodium cf. vivax") ~ "High",
    species_name %in% c("Plasmodium malariae", "Plasmodium ovale", "Plasmodium knowlesi") ~ "Moderate",
    TRUE ~ "Low"),
  risk = factor(risk, levels = c("Low", "Moderate", "High"), ordered = TRUE))

# test dataframe
df_Plasmodium_risk_test <- df_Plasmodium %>%
  dplyr::select(species_name, risk, lon, lat)


# I was a little confused here, there is no data for likelihood of contracting malaria in a geographical region, the data that was used is more accurately described as the frequency of higher-risk species at varrying latitudes and longitudes. there are many things that play into infection risk and though an increased frequency of high risk species may effect the frequency of malaria there may be other factors in play that effect the number of plasmodium samples recorded. So I'm not sure that this is the best test to run.

# The WHO states that the African Region continues to carry a disproportionately high share of the global malaria burden, with  Nigeria (30.9%), the Democratic Republic of the Congo (11.3%), Niger (5.9%) and United Republic of Tanzania making up over half of the deaths in all of Africa (4.3%). https://www.who.int/news-room/fact-sheets/detail/malaria.

# this is important to note as Nigeria comes in 29th in number of records in this data set, with only 5 records. thats below the US which comes in 15th and also below china who reported 0 indigenous malaria cases gaining them a malaria free certificate by the WHO.

# I calcualted the number of high risk records per country using this code
# high_risk_countries <- df_Plasmodium %>%
# filter(!is.na(country), risk == "High") %>%
# group_by(country) %>%
# summarise(n_high_risk = n(), .groups = "drop") %>%
# arrange(desc(n_high_risk))

# and Nigeria unfortunately wasn't on the list. I'm trying to think of a better way to model this or a similar but slightly different analysis question that could be addressed instead.



# the ordinal logistic statistical test doesn't quite model the relationship between number of plasmodium bins and likelihood of contracting malaria in a geographical region, as it doesn't answer the question: As frequency of bins increases, does the probility of infection risk change?

# A more acurate question it answers is: As we move geographically across longitude and latitude, does the probability of being in a higher malaria-risk category change?

# the line exp(coef(malaria_prob)), converts logistic regression coefficients into odds ratios. where, an odds ratio > 1, increases odds of being in a higher risk category and odds ratio < 1, decreases odds of being in a higher risk category.

# so the resulting long = 1.0108553 and lat = 0.9682605, mean: each unit increase in longitude increases the odds of higher risk by 1.08% and each unit increase in latitude decreases the odds of higher risk by 0.032%.

# which I do not think is the analysis you were going for. MAYBE. im not too sure myself.


# Instead you could analize Risk level by country!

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


# Or could you geographically map risk levels as points (but this one feels a little too similar to analysis 2)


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
