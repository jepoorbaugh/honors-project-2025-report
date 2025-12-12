#' ---
#' title: "Honors Project Report"
#' author: "Ethan Poorbaugh"
#' date: "2025-10-10"
#' output: html_document
#' ---

## Load our packages
pacman::p_load(here, dplyr, tidyr, pander, readr, ggplot2, stringr, forcats)

## This CSV relates sample location to the sample IDs found in the other datasets
sample_information <- read_csv(here("data", "JVB4705-samples (1).csv"))

#Rename column to corresponding name in species_data
sample_information$sample_id <- sample_information$SampleId

sample_information <- sample_information[c("sample_id", "SiteName")]

## This CSV shows the species found in the survey and their frequency at each sample location
species_data <- read_csv(here("data", "JVB4705-MiFishU-read-data-2.csv"))

# Remove suffix from species_id column names
species_data <- species_data %>%
  rename_with(~ str_replace(.x, "\\.1$", ""))

# Remove ...17 column, as it does not corespond to a defined sample. 
#species_data <- species_data %>%
#  select(-`...17`)

# Put data in long form
long_species <- species_data %>%
  select(-one_of("TestId", "ESVId", "sequence")) %>%
  pivot_longer(
  cols=-c( Kingdom, Phylum, Class, Order, Family, Genus, Species, "% match", "# species"),
  names_to="sample_id",
  values_to ="hits",
)

total_hits <- long_species %>% 
  group_by(sample_id) %>%
  summarize(total=sum(hits))

long_species <- long_species %>%
  left_join(total_hits, by = "sample_id") %>%
  mutate(proportion = hits / total)

# Join on sample ID to get site names
long_species <- long_species %>% 
  left_join(sample_information, by="sample_id")


## Create a function to save a ggplot plot to a file with a safe name
save_plot <- function(p) {
  # Save the plot to a PDF
  safe_title <- gsub("[^[:alnum:] _-]", "", p$label$title)
  safe_title <- gsub("[[:space:]]+", "_", safe_title)
  
  ggsave(paste0(safe_title, ".png"), p, width = 8, height = 6, dpi=300)
}

## Goal: Create bar chart to show # of unique taxa at each location
graph_unique_taxa <- function(data, taxa, graph_figure) {
  
  # Create a sym of the taxa to use
  taxa_sym <- rlang::sym(taxa)
  
  # Filter for only hits > 0
  present_species <- data %>% filter(
    hits > 0
  )
  
  # Group by unique genus 
  taxa_per_sample <- present_species %>% 
    group_by(sample_id, SiteName) %>% 
    summarize(unique_taxa_count = n_distinct(!!taxa_sym))
  
  # Create a plot of the data. 
  p <- ggplot(taxa_per_sample, aes(x = SiteName, y = unique_taxa_count, fill=SiteName)) +
    geom_col() +
    labs(
      title = paste(
        graph_figure, 
        paste(paste(": Number of Unique", taxa), "Found by Sample Location")
      ),
      x = "Sample Locaion",
      y = paste("# of Unique", taxa)
    ) +
    theme_minimal()
  
  print(p)
  
  # Save the plot to a PDF
  save_plot(p)
}

relavent_taxa <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
i <- 1
for (taxa in relavent_taxa) {
  print(graph_unique_taxa(long_species, taxa, ""))
  i <- i + 1
}

#' ---
#' Figure A: the number of unique species found in each sample location. 
#' ---


## Chart 2: Bar chart of Families, 
# with bars broken up to show how amount in each location. 

## Create a function to automatically create a chart given the data and the taxa
graph_abundance_of_unique_taxa <- function(data, column, graph_figure) {
  
  # Create a sym of the column to graph
  taxa_sim = rlang::sym(column)
  
  # Get the number of times each taxa was identified at each sample location
  taxa_by_sample <- data %>%
    group_by(!!taxa_sim, sample_id, SiteName) %>%
    summarize(sample_hits = sum(hits != 0), .groups = "drop")
  
  # Remove all NA values from the data
  taxa_by_sample <- na.omit(taxa_by_sample)
  
  # Get the total number of times each taxa was identified overall
  total_taxa_hits <- data %>% 
    group_by(!!taxa_sim) %>%
    summarize(total_hits = sum(hits != 0), .groups = "drop")
  
  # Join the data
  taxa_by_sample <- taxa_by_sample %>%
    left_join(total_taxa_hits, by = column)
  
  # Plot the data, largest bars first
  p <- ggplot(
    taxa_by_sample, 
    aes(x=reorder(!!taxa_sim, -total_hits), y=sample_hits, fill=SiteName)
  ) +
    geom_col() +
    labs(
      title = paste(graph_figure, paste(column, "Abundance Across Samples")),
      x = column,
      y = "Occurances",
      fill = "Sample"
    ) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  print(p)
  
  # Save the plot to a PDF
  save_plot(p)
}

## Use the function to create a chart for each taxa
relavent_taxa <- list("Class", "Order", "Family", "Genus", "Species")
i <- 1
for (taxa in relavent_taxa) {
  print(graph_abundance_of_unique_taxa(long_species, taxa, ""))
  i <- i + 1
}

## Present species Heatmap
species_by_sample <- long_species %>% 
  group_by(Species, SiteName, sample_id) %>%
  summarize(total_occurances = sum(proportion), .groups="drop")

species_by_sample <- na.omit(species_by_sample)


p <- ggplot(species_by_sample, aes(x=SiteName, y=Species, fill=total_occurances)) +
  geom_tile() +
  labs(
    title="Total Occurances of Taxa by Sample Location",
    x="Sample",
    y="Species",
    fill="# Observations"
  ) + 
  scale_fill_gradient(low = "white", high = "red") + 
  theme_minimal()

print(p)

# Save the plot to a PDF
save_plot(p)

## Create diagrams for Up and Down, Left and Right. 
pacman::p_load(ggVennDiagram)

present_species <- long_species %>%
  filter(hits > 0)

# There are NA's in the Species data, most likely from species where only the genus could be identified. 
species_sets <- present_species %>%
  group_by(sample_id, SiteName) %>%
  summarize(species_list = list(unique(na.omit(Species))))

venn_input <- setNames(species_sets$species_list, species_sets$SiteName)

# First print the venn diagram between the Upstream location and the downstream one
p <- ggVennDiagram(venn_input[c("WR Upstream", "W R downstream")]) + 
coord_flip() + 
scale_fill_gradient(low = "white", high = "red") +
labs(title="Distict Species Present at Upstream Location versus Downstream Location") + 
theme_void()

print(p)

# Save the plot to a PDF
save_plot(p)

# Now print the venn diagram between the lake location and the creek
p <- ggVennDiagram(venn_input[c("SS lake", "Trail creek")]) + 
  coord_flip() + 
  scale_fill_gradient(low = "white", high = "red") +
  labs(title="Distict Species Present in Lake versus Creek") + 
  theme_void()

print(p)

# Save the plot to a PDF
save_plot(p)

##'---
##'Part 2: Statistical tests
##'---

## Setup: Create function for running PERMANOVA between 2 samples
pacman::p_load(vegan, textshape)

## 1. Use PERMANOVA to determine if eDNA is different to survey data

# Get just sample name and genus

genus_total_species <- long_species %>% 
  group_by(Genus, SiteName) %>% 
  summarize(prop = sum(proportion)) %>% 
  mutate(source = "edna")

genus_total_species <- genus_total_species %>% filter(SiteName != "Trail creek")

# Get 2020 survey data
survey_data <- read_csv((here("data", "2020_survey_data.csv")))

long_survey <- survey_data %>% 
  group_by(Genus, Location) %>% 
  summarize(total = sum(Count))  %>% 
  rename(SiteName=Location) %>% 
  mutate(source = "survey")

survey_totals <- survey_data %>% 
  group_by(Location) %>% 
  summarize(overall_total = sum(Count), .groups = "drop") %>% 
  rename(SiteName = Location)

long_survey <- long_survey %>%
  left_join(survey_totals, by = "SiteName") %>%
  mutate(prop = total / overall_total)


all_data <- bind_rows(genus_total_species, long_survey) 

wide <- all_data %>% 
  group_by(SiteName, source, Genus) %>%
  summarize(prop=sum(prop)) %>%
  pivot_wider(
    names_from = Genus,
    values_from = prop,
    values_fill = 0
  ) %>% ungroup()

# Create matrix and save metadata
comm <- wide %>% select(-SiteName, -source)
meta <- wide %>% select(SiteName, source)

# Make sure we keep our row names accessible
meta$id = rownames(meta)

dist_mat <- vegdist(comm, method = "bray")

bd <- betadisper(dist_mat, meta$source)
anova(bd)

adonis2(
  dist_mat ~ source,
  data = meta,
  permutations = 999
)

# 2. Run NMDS
nmds <- metaMDS(comm, distance = "bray", k = 2, trymax = 200)

# 3. Extract NMDS scores
nmds_points <- as.data.frame(nmds$points) %>%
  mutate(id = rownames(comm))

# 4. Merge with metadata
plot_data <- left_join(nmds_points, meta, by = "id")


# 5. Plot NMDS
plot <- ggplot(plot_data, aes(x = MDS1, y = MDS2, color = source)) +
  geom_point(size = 4) +
  theme_minimal() +
  labs(
    title = paste0("Similarity between eDNA and Survey Samples - NMDS (stress = ", round(nmds$stress, 3), ")"),
    x = "NMDS1",
    y = "NMDS2",
    color = "Group"
  ) + 
  stat_ellipse() +
  geom_point(size = 4) +
  theme_minimal()

print(plot)

save_plot(plot)

## Plot Bray-Curtis distance heatmap

bc_df <- as.matrix(dist_mat) %>%
  as.data.frame()
  
bc_df <- bc_df %>% mutate(Sample1 = rownames(bc_df)) %>%
  pivot_longer(
    cols = -Sample1,
    names_to = "Sample2",
    values_to = "Distance"
  )

# Join in metadata
bcdf <- bc_df %>% 
  left_join(meta, by=c("Sample1" = "id")) %>% 
  rename_with(~ paste0(.x, "_1"), -c(Sample1, Sample2, Distance)) %>%
  left_join(meta, by=c("Sample2" = "id")) %>%
  rename_with(~ paste0(.x, "_2"), -c(Sample1, Sample2, Distance, ends_with("_1")))
  
plot <- ggplot(bcdf, aes(x=SiteName_1, y=SiteName_2, fill=Distance)) + 
  geom_tile() +
  labs(x="", y="", title="Bray-Curtis Distance From Each Sample Location") + 
  scale_fill_gradient(low="red", high="white")

print(plot)

save_plot(plot)
