# -----------------------------------------------------------------------------
# 1. Setup
# -----------------------------------------------------------------------------
#if (!require("pacman")) install.packages("pacman")
pacman::p_load(cfbfastR, tidyverse, rstan, ggrepel)

rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores())

# -----------------------------------------------------------------------------
# 2. Data Loading & Filtering (FBS Regular Season + Neutral Site check)
# -----------------------------------------------------------------------------
message("Fetching schedule data...")
target_seasons <- 2015:2024 

raw_schedule <- cfbfastR::load_cfb_schedules(seasons = target_seasons)

# Filter for FBS vs FBS, Regular Season
fbs_games <- raw_schedule |>
  filter(home_division == "fbs" & away_division == "fbs") |>
  filter(season_type == "regular") |>
  filter(!is.na(home_points) & !is.na(away_points)) |>
  # NEW: Calculate Neutral Site Flag
  mutate(
    score_diff = home_points - away_points,
    is_neutral = ifelse(neutral_site == TRUE, 1, 0)
  ) |>
  select(season, week, game_id, score_diff, home_team, away_team, 
         home_conference, away_conference, is_neutral)

# -----------------------------------------------------------------------------
# 3. Prepare Data for Stan (Fast Index Method)
# -----------------------------------------------------------------------------
# Create Season Index
games_context <- fbs_games |>
  select(season, week, game_id, score_diff, is_neutral) |>
  mutate(season_index = season - min(season) + 1)

# NEW: Create Integer Map for Teams (Replaces the slow Matrix)
all_teams <- unique(c(fbs_games$home_team, fbs_games$away_team))
team_map <- tibble(team = sort(all_teams)) |> 
  mutate(team_id = row_number())

# Join IDs to the games
model_data <- fbs_games |>
  mutate(season_index = season - min(season) + 1) |>
  left_join(team_map, by = c("home_team" = "team")) |>
  rename(home_id = team_id) |>
  left_join(team_map, by = c("away_team" = "team")) |>
  rename(away_id = team_id)

# Save team names vector for post-processing
team_names <- team_map$team 

# -----------------------------------------------------------------------------
# 4. Stan Model (Hierarchical HFA)
# -----------------------------------------------------------------------------
stan_code <- "
data{
 int<lower = 1> N_games; 
 int<lower = 1> N_teams;
 int<lower = 1> N_seasons;
 vector[N_games] y;
 
 // FAST INPUTS (Indices instead of Matrix)
 int<lower=1> home_id[N_games];
 int<lower=1> away_id[N_games];
 int<lower=1> season[N_games];
 int<lower=0, upper=1> is_neutral[N_games];
}

parameters {
 matrix[N_seasons, N_teams] thetas;
 real<lower = 0> sigma_games;
 real<lower = 0> sigma_teams;
 real<lower = 0> sigma_seasons;
 real<lower = 0, upper = 1> gamma;
 
 // HIERARCHICAL HFA PARAMETERS
 vector[N_teams] hfa_raw;      // Unit Normal deviations
 real mu_hfa;                  // League Average HFA
 real<lower=0> sigma_hfa;      // Variation of HFA
}

transformed parameters {
 // Construct actual HFA vector
 vector[N_teams] hfa;
 hfa = mu_hfa + hfa_raw * sigma_hfa;
}

model {
 vector[N_games] game_pred;
 
 // Fast Vectorized Prediction
 for (i in 1:N_games) {
   game_pred[i] = thetas[season[i], home_id[i]] - 
                  thetas[season[i], away_id[i]] + 
                  (hfa[home_id[i]] * (1 - is_neutral[i]));
 }
 
 y ~ normal(game_pred, sigma_games);
 
 // State Space Evolution
 for (j in 1:N_teams) {
   thetas[1, j] ~ normal(0, sigma_teams);
   if (N_seasons > 1) {
     for (s in 2:N_seasons) {
       thetas[s, j] ~ normal(gamma * thetas[s - 1, j], sigma_seasons);
     }
   }
 }
 
 // Priors
 sigma_games ~ normal(0, 5);
 sigma_teams ~ normal(0, 5);
 sigma_seasons ~ normal(0, 5);
 gamma ~ uniform(0, 1);
 
 // HFA Priors
 hfa_raw ~ std_normal();
 mu_hfa ~ normal(2.5, 2); 
 sigma_hfa ~ normal(0, 2);
}
"

stan_data <- list(
  N_games = nrow(model_data),
  N_teams = nrow(team_map),
  N_seasons = max(model_data$season_index),
  y = model_data$score_diff,
  home_id = model_data$home_id,
  away_id = model_data$away_id,
  season = model_data$season_index,
  is_neutral = model_data$is_neutral
)

# Re-run the fit with stricter controls
message("Refitting with higher adapt_delta to fix divergences...")

fit_hfa <- stan(
  model_code = stan_code, 
  data = stan_data, 
  chains = 4, 
  
  # 1. Increase iterations to fix "Bulk ESS too low"
  iter = 4000,           
  warmup = 1000,         
  
  # 2. Add control list to fix "Divergent transitions"
  control = list(
    adapt_delta = 0.99,  # Default is 0.8. Increasing to 0.99 forces smaller steps.
    max_treedepth = 15   # Allows the sampler to think longer about difficult steps.
  ),
  
  seed = 123
)

# Check if warnings persist
check_hmc_diagnostics(fit_hfa)

saveRDS(fit_hfa, file = "fbs_ratings_model_hfa.rds")
message("Model saved successfully!")

# -----------------------------------------------------------------------------
# 5. Post-Processing: Create Master Ratings Data Frame
# -----------------------------------------------------------------------------
message("Processing results for visualization...")

posterior_samples <- as.data.frame(fit_hfa)
min_year <- min(model_data$season)

# Helper: Extract all ratings and pivot to long format
ratings_long <- posterior_samples |>
  select(starts_with("thetas")) |>
  pivot_longer(everything(), names_to = "param", values_to = "rating") |>
  mutate(
    indices = str_extract_all(param, "\\d+"),
    season_idx = map_int(indices, ~as.integer(.x[1])),
    team_idx   = map_int(indices, ~as.integer(.x[2]))
  ) |>
  group_by(season_idx, team_idx) |>
  summarise(
    rating_mean = mean(rating),
    rating_lower = quantile(rating, 0.05),
    rating_upper = quantile(rating, 0.95),
    .groups = "drop"
  ) |>
  mutate(
    season = season_idx + min_year - 1,
    team = team_names[team_idx] # Uses the map from Step 3
  )

# -----------------------------------------------------------------------------
# 6. Add Conference Info
# -----------------------------------------------------------------------------
conf_map <- bind_rows(
  fbs_games |> select(season, team = home_team, conference = home_conference),
  fbs_games |> select(season, team = away_team, conference = away_conference)
) |> distinct()

final_ratings_df <- ratings_long |>
  left_join(conf_map, by = c("season", "team")) |>
  filter(!is.na(conference)) 

print(head(final_ratings_df))

# -----------------------------------------------------------------------------
# Analyze "Toughest Places to Play"
# -----------------------------------------------------------------------------

# 1. Collect every unique team name found in the schedule (Home or Away)
all_teams <- unique(c(fbs_games$home_team, fbs_games$away_team))

# 2. Create a table sorting them alphabetically and assigning IDs
team_map <- tibble(team = sort(all_teams)) |> 
  mutate(team_id = row_number())
posterior_samples <- as.data.frame(fit_hfa)

# Extract HFA means for all teams
hfa_means <- colMeans(posterior_samples[, grep("hfa\\[", names(posterior_samples))])
hfa_df <- tibble(
  team = team_map$team,
  hfa_points = hfa_means
) |>
  arrange(desc(hfa_points))

print("Top 10 Toughest Places to Play (Estimated HFA):")
print(head(hfa_df, 10))

#theme
theme_538 <- function(base_size = 12, base_family = "Chivo") {
  theme_grey(base_size = base_size, base_family = base_family) %+replace%
    theme(
      # drop minor gridlines and axis-ticks
      panel.grid.minor = element_blank(),
      axis.ticks = element_blank(),
      # change font elements/family
      text = element_text(family = "Chivo", size = base_size),
      axis.text = element_text(face = "bold", color = "grey", size = base_size),
      axis.title = element_text(face = "bold", size = rel(1.33)),
      axis.title.x = element_text(margin = margin(0.5, 0, 0, 0, unit = "cm")),
      axis.title.y = element_text(margin = margin(0, 0.5, 0, 0, unit = "cm"), angle =90),
      plot.title = element_text(face = "bold", size = rel(1.67), hjust = 0),
      plot.title.position = "plot",
      plot.subtitle = element_text(size = 16, margin = margin(0.2, 0, 1, 0, unit = "cm"), hjust = 0),
      plot.caption = element_text(size = 10, margin = margin(1, 0, 0, 0, unit = "cm"), hjust = 1),
      # change plot colors for the background/panel elements
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      panel.grid.major =  element_line(color = "#d0d0d0"),
      panel.border = element_blank(),
      # shrinks margin and simplify the strip/facet elements
      plot.margin = margin(0.5, 1, 0.5, 1, unit = "cm"),
      strip.background = element_blank(),
      strip.text = element_text(size = rel(1.33), face = "bold")
    )
} 


# Histogram of Home Advantages
ggplot(hfa_df, aes(x = hfa_points)) +
  geom_histogram(binwidth = 0.1, fill = "firebrick", color = "white") +
  geom_vline(xintercept = mean(hfa_df$hfa_points), linetype = "dashed") +
  #theme_minimal() +
  labs(title = "Distribution of Home Field Advantage in FBS",
       subtitle = "Data from 2014-24",
       x = "Points Advantage", y = "Count of Teams") +
  theme_538()




# -----------------------------------------------------------------------------
# 7. Visualizations
# -----------------------------------------------------------------------------

# --- Plot A: Ratings by Conference (Boxplots) ---
rating_boxplot <- final_ratings_df |>
  # Filter out independents or small conferences if desired, keeping all for now
  ggplot(aes(x = reorder(conference, rating_mean), y = rating_mean, fill = conference)) +
  geom_boxplot(outlier.alpha = 0.2, alpha = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  coord_flip() +
  scale_color_brewer(palette="Set3")+
  scale_fill_brewer(palette = "Set3") +
  facet_wrap(~season) +
  theme_minimal() +
  labs(
    title = "FBS Team Strength by Conference",
    subtitle = "Glickman Bayesian Ratings (Zero = Average FBS Team)",
    x = "",
    y = "Team Rating"
  ) +
  theme(legend.position = "none")+
  theme_538()

print(rating_boxplot)

ggsave(
  filename = "rating_boxplot.png",
  plot = rating_boxplot,
  width = 12,       # Width
  height = 8,       # Height
  units = "in",     # Units: "in", "cm", "mm", or "px"
  dpi = 300         # Resolution (300 is standard for print/high-quality)
)

# --- Plot B: Team Evolution with Confidence Bounds (Top 10 View) ---
# To make this readable, we filter for the Top 10 teams of the *most recent* season
top_teams_current <- final_ratings_df |>
  filter(season == max(season)) |>
  slice_max(order_by = rating_mean, n = 12) |>
  pull(team)

top12_rating <- final_ratings_df |>
  filter(team %in% top_teams_current) |>
  ggplot(aes(x = season, y = rating_mean, color = team, group = team)) +
  # Add confidence ribbons
  # geom_ribbon(aes(ymin = rating_lower, ymax = rating_upper, fill = team), 
  #            alpha = 0.15, color = NA) +
  # Add trend lines and points
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  # Add labels to the end of the lines
  geom_text_repel(
    data = . %>% filter(season == max(season)),
    aes(label = team),
    nudge_x = 0.2,
    direction = "y",
    hjust = 0
  ) +
  scale_x_continuous(breaks = target_seasons) +
  scale_color_brewer(palette="Paired")+
  scale_fill_brewer(palette = "Paired") +
  theme_538() +
  labs(
    title = "Rating Evolution: Top 12 Teams from 2024",
    subtitle = "9 teams were in playoffs. Ole Miss, Sotuh Carolina, and Miami weren't conference champs.\nMean Glickman rating shown.",
    y = "Team Rating",
    x = "Season"
  ) +
  theme(legend.position = "none", plot.margin = margin(r = 50)) 

print(top12_rating)

ggsave(
  filename = "top12_rating.png",
  plot = top12_rating,
  width = 12,       # Width
  height = 8,       # Height
  units = "in",     # Units: "in", "cm", "mm", or "px"
  dpi = 300         # Resolution (300 is standard for print/high-quality)
)

# Suggestion: To see a specific team, change the filter in p2:
# filter(team == "Michigan" | team == "Ohio State")


# -----------------------------------------------------------------------------
# Select Conferences to Plot
# -----------------------------------------------------------------------------

# -----------------------------------------------------------------------------
# Visualization: Conference Power Rankings
# -----------------------------------------------------------------------------

# 1. Select Conferences
# Options: "SEC", "Big Ten", "ACC", "Big 12", "Pac-12", "Sun Belt", "MAC", etc.
target_conferences <- c("SEC", "Big Ten", "Big 12")

# 2. Filter the master dataframe
conf_data <- final_ratings_df |>
  filter(conference %in% target_conferences)

# 2. Choose how many top teams to label per conference
teams_to_label <- 5

# OPTIONAL: Filter to keep ONLY the top N teams in the dataset
top_teams_list <- conf_data |>
  filter(season == max(season)) |>
  group_by(conference) |>
  slice_max(rating_mean, n = teams_to_label) |>
  pull(team)

conf_data <- conf_data |>
  filter(team %in% top_teams_list)

# 3. Create the Plot
p_conf_ratings <- conf_data |>
  ggplot(aes(x = season, y = rating_mean, group = team)) +
  # A. Zero Line (Average Team Baseline)
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  # B. Confidence Ribbons (Light background context)
  geom_ribbon(aes(ymin = rating_lower, ymax = rating_upper, fill = conference), 
              alpha = 0.1, color = NA, show.legend = FALSE) +
  # C. Mean Rating Lines
  geom_line(aes(color = conference), alpha = 0.6, linewidth = 0.8) +
  # D. Smart Labeling (Only Top 3 per conference in the final year)
  geom_text_repel(
    data = conf_data %>% 
      filter(season == max(season)) |> 
      group_by(conference) |> 
      slice_max(order_by = rating_mean, n = 5), 
    aes(label = team, color = conference),
    nudge_x = 0.2, 
    direction = "y",
    hjust = 0,
    size = 3,
    fontface = "bold",
    segment.size = 0.2
  ) +
  # E. Faceting and Styling
  facet_wrap(~conference, scales = "free_y") + 
  scale_x_continuous(breaks = unique(conf_data$season), 
                     expand = expansion(mult = c(0.05, 0.2))) + # Extra space for labels
  scale_color_brewer(palette = "Dark2") + 
  scale_fill_brewer(palette = "Dark2") +
  theme_minimal() +
  labs(
    title = "NCAA Conference Power Rankings",
    subtitle = "Glickman Bayesian Ratings Evolution (Top 5 teams from 2024 labeled). 90% credible intervals shown",
    y = "Team Rating",
    x = "Season"
  ) +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 16, face = "bold")
  )

print(p_conf_ratings)

ggsave(
  filename = "p_conf_ratings.png",
  plot = p_conf_ratings,
  width = 12,       # Width
  height = 8,       # Height
  units = "in",     # Units: "in", "cm", "mm", or "px"
  dpi = 300         # Resolution (300 is standard for print/high-quality)
)

# Another version of above plot 

# -----------------------------------------------------------------------------
# 1. CONFIGURATION
# -----------------------------------------------------------------------------
# Choose conferences
target_conferences <- c("SEC", "Big Ten")

# Choose how many teams to show per conference (e.g., Top 8)
num_teams_to_plot <- 6

# -----------------------------------------------------------------------------
# 2. FILTERING DATA
# -----------------------------------------------------------------------------
# Step A: Identify the Top N teams per conference based on the LATEST season
top_teams_list <- final_ratings_df |>
  filter(conference %in% target_conferences) |>
  filter(season == max(season)) |>
  group_by(conference) |>
  slice_max(order_by = rating_mean, n = num_teams_to_plot) |>
  pull(team)

# Step B: Filter the main dataset to include ONLY these teams
plot_data <- final_ratings_df |>
  filter(team %in% top_teams_list) |>
  filter(conference %in% target_conferences) # Safety check

# -----------------------------------------------------------------------------
# 3. COLOR GENERATION
# -----------------------------------------------------------------------------
# Generate distinct colors for just the plotted teams
unique_teams <- unique(plot_data$team)
my_colors <- scales::hue_pal()(length(unique_teams))
names(my_colors) <- unique_teams

# -----------------------------------------------------------------------------
# 4. VISUALIZATION
# -----------------------------------------------------------------------------
p_conf_ratings_color <- plot_data |>
  ggplot(aes(x = season, y = rating_mean, group = team)) +
  
  # A. Zero Line
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray60") +
  
  # B. Ribbons (Confidence Intervals)
  geom_ribbon(aes(ymin = rating_lower, ymax = rating_upper, fill = team), 
              alpha = 0.1, color = NA, show.legend = FALSE) +
  
  # C. Trend Lines
  geom_line(aes(color = team), alpha = 0.8, linewidth = 1) +
  
  # D. Labels (For EVERY team shown on the graph)
  geom_text_repel(
    data = plot_data %>% filter(season == max(season)), 
    aes(label = team, color = team),
    nudge_x = 0.2,       
    direction = "y",     
    hjust = 0,           
    fontface = "bold",
    size = 3.5,
    box.padding = 0.2,
    max.overlaps = Inf   # Force all labels to appear
  ) +
  
  # E. Formatting
  facet_wrap(~conference, scales = "free_y") +
  scale_color_manual(values = my_colors) +
  scale_fill_manual(values = my_colors) +
  scale_x_continuous(breaks = unique(plot_data$season), 
                     expand = expansion(mult = c(0.05, 0.45))) + # Extra space for labels
  
  theme_minimal() +
  labs(
    title = "NCAA Conference Power Rankings",
    subtitle = "Glickman Bayesian Ratings Evolution (Top 6 teams from 2024 labeled). 90% credible intervals shown",
    y = "Team Rating",
    x = "Season"
  ) +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, face = "bold")
  )

print(p_conf_ratings_color)

ggsave(
  filename = "p_conf_ratings_color.png",
  plot = p_conf_ratings_color,
  width = 12,       # Width
  height = 8,       # Height
  units = "in",     # Units: "in", "cm", "mm", or "px"
  dpi = 300         # Resolution (300 is standard for print/high-quality)
)
# -----------------------------------------------------------------------------
# 2024 COLLEGE FOOTBALL PLAYOFF SIMULATION
# -----------------------------------------------------------------------------

# --- SETUP: Extract Ratings and HFA from your Model ---


# 1. Get Team Ratings (Thetas) for the latest season
# (Assuming 2024 is the latest season in your data)
latest_season_idx <- 10 # Or set manually to 3 (if 2024 is 3rd year)
theta_cols <- grep(paste0("thetas\\[", latest_season_idx), names(posterior_samples), value = TRUE)

# Create a simple lookup vector for ratings
team_ratings <- colMeans(posterior_samples[, theta_cols])
names(team_ratings) <- team_map$team # Ensure team_map is loaded!


# 2. Get Home Field Advantage (HFA)
hfa_cols <- grep("hfa\\[", names(posterior_samples), value = TRUE)
team_hfa <- colMeans(posterior_samples[, hfa_cols])
names(team_hfa) <- team_map$team

# 3. Simulation Helper Function
# This function simulates a single game outcome
play_game <- function(home_team, away_team, neutral = FALSE) {
  
  # Get Ratings (Default to 0 if not found)
  r_home <- ifelse(home_team %in% names(team_ratings), team_ratings[home_team], 0)
  r_away <- ifelse(away_team %in% names(team_ratings), team_ratings[away_team], 0)
  
  # Get HFA (Only applies if NOT neutral)
  adv <- ifelse(home_team %in% names(team_hfa), team_hfa[home_team], 0)
  if(neutral) adv <- 0
  
  # Predict Score Diff (Mean)
  pred_diff <- r_home - r_away + adv
  
  # Add noise to simulate a real game result (using model's game variance)
  # You can remove 'rnorm' if you just want the "Paper Winner"
  simulated_score_diff <- rnorm(1, mean = pred_diff, sd = 12) # ~12 is typical NFL/CFB std dev
  
  return(list(
    winner = ifelse(simulated_score_diff > 0, home_team, away_team),
    margin = round(abs(simulated_score_diff), 1),
    spread_pred = round(pred_diff, 1)
  ))
}




# 1. Define the Bracket Seeds (Based on your Image)
seeds_2024 <- list(
  # First Round Byes (Seeds 1-4)
  s1 = "Oregon",
  s2 = "Georgia",
  s3 = "Boise State",
  s4 = "Arizona State",
  
  # First Round Matchups (Seeds 5-12)
  # Format: c(Home, Away)
  g1 = c("Ohio State", "Tennessee"),  # 8 vs 9
  g2 = c("Texas", "Clemson"),         # 5 vs 12
  g3 = c("Penn State", "SMU"),        # 6 vs 11
  g4 = c("Notre Dame", "Indiana")     # 7 vs 10
)

# 2. Configuration: Set Neutral Status for each Round
# You can change these to TRUE/FALSE as desired
settings <- list(
  r1_neutral = FALSE, # Seeds 5-8 Host
  qf_neutral = TRUE,  # Bowl Games
  sf_neutral = TRUE,  # Bowl Games
  f_neutral  = TRUE   # Championship
)

message("--- 2024 CFP KICKOFF ---")

# --- ROUND 1 (Campus Sites) ---
message("\n--- FIRST ROUND ---")

# Game 1: 8 vs 9
r1_g1 <- play_game(seeds_2024$g1[1], seeds_2024$g1[2], neutral = settings$r1_neutral)
print(paste0("#8 ", seeds_2024$g1[1], " vs #9 ", seeds_2024$g1[2], 
             " -> Winner: ", r1_g1$winner, " (Margin: ", r1_g1$margin, ")"))

# Game 2: 5 vs 12
r1_g2 <- play_game(seeds_2024$g2[1], seeds_2024$g2[2], neutral = settings$r1_neutral)
print(paste0("#5 ", seeds_2024$g2[1], " vs #12 ", seeds_2024$g2[2], 
             " -> Winner: ", r1_g2$winner, " (Margin: ", r1_g2$margin, ")"))

# Game 3: 6 vs 11
r1_g3 <- play_game(seeds_2024$g3[1], seeds_2024$g3[2], neutral = settings$r1_neutral)
print(paste0("#6 ", seeds_2024$g3[1], " vs #11 ", seeds_2024$g3[2], 
             " -> Winner: ", r1_g3$winner, " (Margin: ", r1_g3$margin, ")"))

# Game 4: 7 vs 10
r1_g4 <- play_game(seeds_2024$g4[1], seeds_2024$g4[2], neutral = settings$r1_neutral)
print(paste0("#7 ", seeds_2024$g4[1], " vs #10 ", seeds_2024$g4[2], 
             " -> Winner: ", r1_g4$winner, " (Margin: ", r1_g4$margin, ")"))


# --- QUARTERFINALS (Bowl Sites) ---
message("\n--- QUARTERFINALS ---")

# QF1: #1 vs Winner of 8/9
qf1 <- play_game(seeds_2024$s1, r1_g1$winner, neutral = settings$qf_neutral)
print(paste0("#1 ", seeds_2024$s1, " vs ", r1_g1$winner, 
             " -> Winner: ", qf1$winner))

# QF2: #4 vs Winner of 5/12
qf2 <- play_game(seeds_2024$s4, r1_g2$winner, neutral = settings$qf_neutral)
print(paste0("#4 ", seeds_2024$s4, " vs ", r1_g2$winner, 
             " -> Winner: ", qf2$winner))

# QF3: #3 vs Winner of 6/11
qf3 <- play_game(seeds_2024$s3, r1_g3$winner, neutral = settings$qf_neutral)
print(paste0("#3 ", seeds_2024$s3, " vs ", r1_g3$winner, 
             " -> Winner: ", qf3$winner))

# QF4: #2 vs Winner of 7/10
qf4 <- play_game(seeds_2024$s2, r1_g4$winner, neutral = settings$qf_neutral)
print(paste0("#2 ", seeds_2024$s2, " vs ", r1_g4$winner, 
             " -> Winner: ", qf4$winner))


# --- SEMIFINALS (Neutral) ---
message("\n--- SEMIFINALS ---")

# SF1: Winner QF1 vs Winner QF2
sf1 <- play_game(qf1$winner, qf2$winner, neutral = settings$sf_neutral)
print(paste0("Semi 1: ", qf1$winner, " vs ", qf2$winner, 
             " -> Winner: ", sf1$winner))

# SF2: Winner QF3 vs Winner QF4
sf2 <- play_game(qf3$winner, qf4$winner, neutral = settings$sf_neutral)
print(paste0("Semi 2: ", qf3$winner, " vs ", qf4$winner, 
             " -> Winner: ", sf2$winner))


# --- NATIONAL CHAMPIONSHIP ---
message("\n--- NATIONAL CHAMPIONSHIP ---")
final <- play_game(sf1$winner, sf2$winner, neutral = settings$f_neutral)

print(paste0("CHAMPION: ", final$winner, " (beat ", 
             ifelse(final$winner == sf1$winner, sf2$winner, sf1$winner), 
             " by ", final$margin, ")"))


# Simulation based CFP Run

# --- SETUP UPDATE: Get Model Variance ---
if (!exists("posterior_samples")) {
  stop("Please run the 'Setup' block from the previous step first!")
}

# Extract sigma_games (The standard deviation of game outcomes)
# If using the latest model, this should be around ~13 points
if ("sigma_games" %in% names(posterior_samples)) {
  game_noise <- mean(posterior_samples$sigma_games)
} else {
  game_noise <- 13.5 # Fallback average for CFB
  warning("sigma_games not found. Using default 13.5")
}

message(paste("Simulation Noise (Sigma):", round(game_noise, 2), "points"))

# --- NEW SIMULATION FUNCTION ---
# Runs n_sims (default 10,000) to calculate Win %
simulate_game <- function(home_team, away_team, neutral = FALSE, n_sims = 10000) {
  
  # 1. Get Ratings
  r_home <- ifelse(home_team %in% names(team_ratings), team_ratings[home_team], 0)
  r_away <- ifelse(away_team %in% names(team_ratings), team_ratings[away_team], 0)
  
  # 2. Get HFA
  adv <- ifelse(home_team %in% names(team_hfa), team_hfa[home_team], 0)
  if(neutral) adv <- 0
  
  # 3. Calculate Expected Mean Difference (Spread)
  true_diff <- r_home - r_away + adv
  
  # 4. RUN MONTE CARLO SIMULATION
  # Simulate the game 'n_sims' times with model variance
  sim_results <- rnorm(n_sims, mean = true_diff, sd = game_noise)
  
  # 5. Calculate Metrics
  home_wins <- sum(sim_results > 0)
  prob_home <- home_wins / n_sims
  prob_away <- 1 - prob_home
  
  # Decide Winner (Who has > 50% probability)
  winner <- ifelse(prob_home >= 0.5, home_team, away_team)
  win_prob <- ifelse(winner == home_team, prob_home, prob_away)
  
  return(list(
    winner = winner,
    win_prob = win_prob, # Decimal (0.75)
    spread = round(true_diff, 1),
    loser = ifelse(winner == home_team, away_team, home_team)
  ))
}

# -----------------------------------------------------------------------------
# 2024 BRACKET SIMULATION (With Win Probabilities)
# -----------------------------------------------------------------------------

# (Ensure seeds_2024 and settings from previous script are loaded)
# If not, re-define 'seeds_2024' list from the previous reply.

#message("\n=== 2024 CFP MONTE CARLO (10,000 Sims) ===")

# --- ROUND 1 ---
message("\n--- FIRST ROUND ---")
r1_g1 <- simulate_game(seeds_2024$g1[1], seeds_2024$g1[2], neutral = settings$r1_neutral)
print(paste0("#8 ", seeds_2024$g1[1], " def. #9 ", seeds_2024$g1[2], 
             " (", r1_g1$spread, " pts) | Win Prob: ", scales::percent(r1_g1$win_prob)))

r1_g2 <- simulate_game(seeds_2024$g2[1], seeds_2024$g2[2], neutral = settings$r1_neutral)
print(paste0("#5 ", seeds_2024$g2[1], " def. #12 ", seeds_2024$g2[2], 
             " (", r1_g2$spread, " pts) | Win Prob: ", scales::percent(r1_g2$win_prob)))

r1_g3 <- simulate_game(seeds_2024$g3[1], seeds_2024$g3[2], neutral = settings$r1_neutral)
print(paste0("#6 ", seeds_2024$g3[1], " def. #11 ", seeds_2024$g3[2], 
             " (", r1_g3$spread, " pts) | Win Prob: ", scales::percent(r1_g3$win_prob)))

r1_g4 <- simulate_game(seeds_2024$g4[1], seeds_2024$g4[2], neutral = settings$r1_neutral)
print(paste0("#7 ", seeds_2024$g4[1], " def. #10 ", seeds_2024$g4[2], 
             " (", r1_g4$spread, " pts) | Win Prob: ", scales::percent(r1_g4$win_prob)))

# --- QUARTERS ---
message("\n--- QUARTERFINALS ---")
# QF1: #1 vs Winner 8/9
qf1 <- simulate_game(seeds_2024$s1, r1_g1$winner, neutral = settings$qf_neutral)
print(paste0("#1 ", seeds_2024$s1, " vs ", r1_g1$winner, 
             " -> Winner: ", qf1$winner, " (", scales::percent(qf1$win_prob), ")"))

# QF2: #4 vs Winner 5/12
qf2 <- simulate_game(seeds_2024$s4, r1_g2$winner, neutral = settings$qf_neutral)
print(paste0("#4 ", seeds_2024$s4, " vs ", r1_g2$winner, 
             " -> Winner: ", qf2$winner, " (", scales::percent(qf2$win_prob), ")"))

# QF3: #3 vs Winner 6/11
qf3 <- simulate_game(seeds_2024$s3, r1_g3$winner, neutral = settings$qf_neutral)
print(paste0("#3 ", seeds_2024$s3, " vs ", r1_g3$winner, 
             " -> Winner: ", qf3$winner, " (", scales::percent(qf3$win_prob), ")"))

# QF4: #2 vs Winner 7/10
qf4 <- simulate_game(seeds_2024$s2, r1_g4$winner, neutral = settings$qf_neutral)
print(paste0("#2 ", seeds_2024$s2, " vs ", r1_g4$winner, 
             " -> Winner: ", qf4$winner, " (", scales::percent(qf4$win_prob), ")"))

# --- SEMIS & FINAL ---
message("\n--- SEMIFINALS ---")
sf1 <- simulate_game(qf1$winner, qf2$winner, neutral = settings$sf_neutral)
print(paste0("Semi 1: ", qf1$winner, " vs ", qf2$winner, 
             " -> Winner: ", sf1$winner, " (", scales::percent(sf1$win_prob), ")"))

sf2 <- simulate_game(qf3$winner, qf4$winner, neutral = settings$sf_neutral)
print(paste0("Semi 2: ", qf3$winner, " vs ", qf4$winner, 
             " -> Winner: ", sf2$winner, " (", scales::percent(sf2$win_prob), ")"))

message("\n--- CHAMPIONSHIP ---")
final <- simulate_game(sf1$winner, sf2$winner, neutral = settings$f_neutral)
print(paste0("🏆 CHAMPION: ", final$winner, " (Probability: ", scales::percent(final$win_prob), " vs ", final$loser, ")"))


## Top 25 Teams in 24 season ## 

library(tidyverse)

library(tidyverse)
library(gt)
library(gtExtras)

# -----------------------------------------------------------------------------
# 1. LOAD AND PROCESS THE CSV
# -----------------------------------------------------------------------------
# Read the file with the columns: team, rating_mean, rating_lower, etc.
raw_glickman <- read.csv("top_25_rankings_2024.csv", stringsAsFactors = FALSE)

# Process to add Rank and Format Columns
glickman_df <- raw_glickman |>
  # 1. Ensure it's sorted by rating (Highest to Lowest)
  arrange(desc(rating_mean)) |>
  
  # 2. Add the Rank column (1 to 25)
  mutate(
    Glickman_Rank = row_number(), 
    
    # 3. Create the Rating_CI string: "[Lower, Upper]"
    Rating_CI = paste0("[", round(rating_lower, 2), ", ", round(rating_upper, 2), "]"),
    
    # 4. Round the main rating for display
    Rating = round(rating_mean, 2)
  ) |>
  
  # 5. Select and Rename to match the join logic (team -> Team)
  dplyr::select(Team = team, Glickman_Rank, Rating, Rating_CI)

# -----------------------------------------------------------------------------
# 2. DEFINE OFFICIAL CFP RANKINGS (2024 Final)
# -----------------------------------------------------------------------------
cfp_rankings <- tibble(
  CFP_Rank = 1:25,
  Team = c(
    "Oregon", "Georgia", "Texas", "Penn State", "Notre Dame",
    "Ohio State", "Tennessee", "Indiana", "Boise State", "SMU",
    "Alabama", "Arizona State", "Miami", "Ole Miss", "South Carolina",
    "Clemson", "BYU", "Iowa State", "Missouri", "Illinois",
    "Syracuse", "Army", "Colorado", "UNLV", "Memphis"
  )
)

# -----------------------------------------------------------------------------
# 3. MERGE AND CREATE TABLE
# -----------------------------------------------------------------------------
# Join Official List with Model List
comparison_df <- cfp_rankings |>
  left_join(glickman_df, by = "Team") |>
  mutate(
    # Determine Match Status for coloring
    # If Model Rank is missing (NA), it means the team wasn't in the CSV's Top 25
    Match_Status = case_when(
      is.na(Glickman_Rank) ~ "Not in Model Top 25",
      Glickman_Rank == CFP_Rank ~ "Match",
      TRUE ~ "Mismatch"
    )
  )

# Generate the gt Table
comparison_table <- comparison_df |>
  gt() |>
  
  # Header
  tab_header(
    title = md("**2024 Playoff Ranking Comparison**"),
    subtitle = "Official Committee Ranks vs. Bayesian Model"
  ) |>
  
  # Label Formatting
  cols_label(
    CFP_Rank = "CFP Rank",
    Glickman_Rank = "Model Rank",
    Rating_CI = "95% CI"
  ) |>
  
  # Handle NAs for teams not in Model Top 25
  sub_missing(
    columns = c(Glickman_Rank, Rating, Rating_CI),
    missing_text = "--"
  ) |>
  
  # --- CONDITIONAL FORMATTING ---
  # Green for Exact Match
  tab_style(
    style = list(
      cell_fill(color = "#d4edda"), 
      cell_text(color = "#155724", weight = "bold")
    ),
    locations = cells_body(
      columns = Glickman_Rank,
      rows = Match_Status == "Match"
    )
  ) |>
  # Red for Mismatch
  tab_style(
    style = list(
      cell_fill(color = "#f8d7da"),
      cell_text(color = "#721c24")
    ),
    locations = cells_body(
      columns = Glickman_Rank,
      rows = Match_Status == "Mismatch"
    )
  ) |>
  
  # Theme
  gt_theme_nytimes() |>
  tab_options(table.font.size = 14)

# Display
print(comparison_table)

# Save as HTML (can be screenshotted or opened in browser)
gtsave(comparison_table, "cfp_vs_glickman_comparison.html")

## Different version ## 

# -----------------------------------------------------------------------------
# 1. LOAD AND PROCESS MODEL DATA
# -----------------------------------------------------------------------------
if(file.exists("top_25_rankings_2024.csv")) {
  raw_glickman <- read.csv("top_25_rankings_2024.csv", stringsAsFactors = FALSE)
} else {
  stop("Please ensure 'top_25_rankings_2024.csv' is in your directory.")
}

glickman_df <- raw_glickman |>
  arrange(desc(rating_mean)) |>
  mutate(
    Glickman_Rank = row_number(),
    Rating_CI = paste0("[", round(rating_lower, 2), ", ", round(rating_upper, 2), "]"),
    Rating = round(rating_mean, 2)
  ) |>
  select(Team = team, Glickman_Rank, Rating, Rating_CI)

# -----------------------------------------------------------------------------
# 2. DEFINE OFFICIAL CFP RANKINGS
# -----------------------------------------------------------------------------
cfp_rankings <- tibble(
  CFP_Rank = 1:25,
  Team = c(
    "Oregon", "Georgia", "Texas", "Penn State", "Notre Dame",
    "Ohio State", "Tennessee", "Indiana", "Boise State", "SMU",
    "Alabama", "Arizona State", "Miami", "Ole Miss", "South Carolina",
    "Clemson", "BYU", "Iowa State", "Missouri", "Illinois",
    "Syracuse", "Army", "Colorado", "UNLV", "Memphis"
  )
)

# -----------------------------------------------------------------------------
# 3. MERGE AND APPLY NEW LOGIC
# -----------------------------------------------------------------------------
comparison_df <- cfp_rankings |>
  left_join(glickman_df, by = "Team") |>
  mutate(
    # NEW CRITERIA: Both must be <= 12 to be a "Match"
    Match_Status = case_when(
      is.na(Glickman_Rank) ~ "Not in Model Top 25",
      CFP_Rank <= 12 & Glickman_Rank <= 12 ~ "Match",
      TRUE ~ "Mismatch"
    )
  )

# -----------------------------------------------------------------------------
# 4. CREATE VISUAL TABLE
# -----------------------------------------------------------------------------
comparison_table <- comparison_df |>
  gt() |>
  
  # Header
  tab_header(
    title = md("**2024 Playoff Line-up Consensus Check**"),
    subtitle = "Green = Team is inside the Top 12 in BOTH rankings"
  ) |>
  
  # Columns
  cols_label(
    CFP_Rank = "CFP Rank",
    Glickman_Rank = "Model Rank",
    Rating_CI = "95% CI"
  ) |>
  
  # Handle Missing
  sub_missing(
    columns = c(Glickman_Rank, Rating, Rating_CI),
    missing_text = "--"
  ) |>
  
  # --- CONDITIONAL FORMATTING (Top 12 Consensus) ---
  
  # Green: Safe (In Top 12 for both)
  tab_style(
    style = list(
      cell_fill(color = "#d4edda"), 
      cell_text(color = "#155724", weight = "bold")
    ),
    locations = cells_body(
      rows = Match_Status == "Match"
    )
  ) |>
  
  # Red: Danger/Disagreement (Out of Top 12 in at least one)
  # tab_style(
  #   style = list(
  #     cell_fill(color = "#f8d7da"),
  #     cell_text(color = "#721c24")
  #   ),
  #   locations = cells_body(
  #     rows = Match_Status == "Mismatch"
  #   )
  # ) |>
  
  # Theme
  gt_theme_nytimes() |>
  tab_options(table.font.size = 14)

# Print
print(comparison_table)

gtsave(comparison_table, "cfp_vs_glickman_comparison.html")

ggsave(
  filename = "comparison_table.png",
  plot = comparison_table,
  width = 12,       # Width
  height = 8,       # Height
  units = "in",     # Units: "in", "cm", "mm", or "px"
  dpi = 300         # Resolution (300 is standard for print/high-quality)
)


## 2024 Playoff Bracket: Simulations vs Actual Result ## 

library(tidyverse)
library(scales)
library(ggtext) # Required for bolding text inside labels

# -----------------------------------------------------------------------------
# 1. SETUP: ACTUAL SCORES & SIMULATION
# -----------------------------------------------------------------------------
# (Same map as before)
actual_scores_map <- tibble(
  Matchup_Key = c(
    "Ohio State vs Tennessee", "Texas vs Clemson", "Penn State vs SMU", "Notre Dame vs Indiana",
    "Oregon vs Ohio State", "Arizona State vs Texas", "Boise State vs Penn State", "Georgia vs Notre Dame",
    "Ohio State vs Texas", "Notre Dame vs Penn State", "Ohio State vs Notre Dame"
  ),
  Real_Score = c(
    "42-17", "38-24", "38-10", "27-17", 
    "41-21", "39-31", "31-14", "23-10",
    "28-14", "27-24", "34-23"
  )
)

simulate_game_data <- function(home_team, away_team, neutral = FALSE, round_name, n_sims = 10000) {
  
  # 1. Get Ratings & HFA
  r_home <- ifelse(home_team %in% names(team_ratings), team_ratings[home_team], 0)
  r_away <- ifelse(away_team %in% names(team_ratings), team_ratings[away_team], 0)
  adv <- ifelse(!neutral & home_team %in% names(team_hfa), team_hfa[home_team], 0)
  
  # 2. Simulate
  true_diff <- r_home - r_away + adv
  sim_results <- rnorm(n_sims, mean = true_diff, sd = game_noise)
  
  # 3. Metrics
  prob_home <- mean(sim_results > 0)
  winner <- ifelse(prob_home >= 0.5, home_team, away_team)
  loser  <- ifelse(winner == home_team, away_team, home_team)
  win_prob <- ifelse(winner == home_team, prob_home, 1 - prob_home)
  pred_spread <- abs(round(true_diff, 1))
  
  # 4. Generate Score
  total_points <- round(rnorm(1, 55, 10))
  if(total_points < pred_spread) total_points <- pred_spread + 3
  w_score <- round((total_points + pred_spread) / 2)
  l_score <- round((total_points - pred_spread) / 2)
  sim_score_str <- paste0(w_score, "-", l_score)
  
  # 5. Get Actual Score
  match_key_1 <- paste(home_team, "vs", away_team)
  match_key_2 <- paste(away_team, "vs", home_team)
  real_score_row <- actual_scores_map |> filter(Matchup_Key %in% c(match_key_1, match_key_2))
  real_score_val <- if(nrow(real_score_row) > 0) real_score_row$Real_Score[1] else NA
  
  return(tibble(
    Round = round_name,
    Matchup = paste(home_team, "vs", away_team),
    Winner = winner,
    Loser = loser,
    Win_Prob = win_prob,
    Sim_Score = sim_score_str,
    Actual_Score = real_score_val
  ))
}

# -----------------------------------------------------------------------------
# 2. RUN SIMULATION
# -----------------------------------------------------------------------------
message("Simulating Tournament...")

# R1
r1_1 <- simulate_game_data(seeds_2024$g1[1], seeds_2024$g1[2], settings$r1_neutral, "R1")
r1_2 <- simulate_game_data(seeds_2024$g2[1], seeds_2024$g2[2], settings$r1_neutral, "R1")
r1_3 <- simulate_game_data(seeds_2024$g3[1], seeds_2024$g3[2], settings$r1_neutral, "R1")
r1_4 <- simulate_game_data(seeds_2024$g4[1], seeds_2024$g4[2], settings$r1_neutral, "R1")

# QF
qf_1 <- simulate_game_data(seeds_2024$s1, r1_1$Winner, settings$qf_neutral, "QF")
qf_2 <- simulate_game_data(seeds_2024$s4, r1_2$Winner, settings$qf_neutral, "QF")
qf_3 <- simulate_game_data(seeds_2024$s3, r1_3$Winner, settings$qf_neutral, "QF")
qf_4 <- simulate_game_data(seeds_2024$s2, r1_4$Winner, settings$qf_neutral, "QF")

# SF
sf_1 <- simulate_game_data(qf_1$Winner, qf_2$Winner, settings$sf_neutral, "SF")
sf_2 <- simulate_game_data(qf_3$Winner, qf_4$Winner, settings$sf_neutral, "SF")

# Final
final <- simulate_game_data(sf_1$Winner, sf_2$Winner, settings$f_neutral, "Final")

# -----------------------------------------------------------------------------
# 3. CREATE BRACKET PLOT (With Bolding)
# -----------------------------------------------------------------------------
results_vec <- bind_rows(r1_1, r1_2, r1_3, r1_4, qf_1, qf_2, qf_3, qf_4, sf_1, sf_2, final)

# Create the HTML Label
# Logic: "<b>Winner</b> vs Loser"
results_vec <- results_vec |>
  mutate(
    # Extract Home/Away from Matchup string to ensure correct order if desired
    # Or just put Winner first. Let's put Winner first for clarity.
    Team_Line = paste0("<span style='color:black'><b>", Winner, "</b></span> vs ", Loser),
    Stats_Line = paste0("Sim: ", Sim_Score, " (", percent(Win_Prob, 1), ")"),
    Act_Line = ifelse(!is.na(Actual_Score), paste0("Act: ", Actual_Score), ""),
    Final_Label = paste(Team_Line, Stats_Line, Act_Line, sep = "<br>")
  )

# Layout
bracket_layout <- tibble(
  Round = c(rep("R1", 4), rep("QF", 4), rep("SF", 2), "Final"),
  y = c(7, 3, 5, 1,   8, 4, 6, 2,   6, 2,   4), 
  x = c(1, 1, 1, 1,   2, 2, 2, 2,   3, 3,   4) 
)
plot_data <- bracket_layout
plot_data$Label <- results_vec$Final_Label
plot_data$Round_Type <- results_vec$Round

# Plot
playoff_sim <- ggplot(plot_data, aes(x = x, y = y)) +
  # Connectors
  geom_segment(aes(x=1.35, xend=1.65, y=7, yend=8), color="grey70") +
  geom_segment(aes(x=1.35, xend=1.65, y=3, yend=4), color="grey70") +
  geom_segment(aes(x=1.35, xend=1.65, y=5, yend=6), color="grey70") +
  geom_segment(aes(x=1.35, xend=1.65, y=1, yend=2), color="grey70") +
  
  geom_segment(aes(x=2.35, xend=2.65, y=8, yend=6), color="grey70") +
  geom_segment(aes(x=2.35, xend=2.65, y=4, yend=6), color="grey70") +
  geom_segment(aes(x=2.35, xend=2.65, y=6, yend=2), color="grey70") +
  geom_segment(aes(x=2.35, xend=2.65, y=2, yend=2), color="grey70") +
  
  geom_segment(aes(x=3.35, xend=3.65, y=6, yend=4), color="grey70") +
  geom_segment(aes(x=3.35, xend=3.65, y=2, yend=4), color="grey70") +
  
  # Game Boxes (Using geom_richtext for HTML/Markdown)
  geom_richtext(aes(label = Label, fill = Round_Type), 
                size = 2.8, 
                color = "grey20",
                fill = "white", # White background for readability
                label.color = NA, # No border
                label.padding = unit(0.4, "lines")) +
  
  # Colored Borders via a separate geom if you want round colors?
  # Or just map fill to round like before. Let's map fill but keep text readable.
  geom_richtext(aes(label = Label, fill = Round_Type), 
                size = 2.8, color = "white",
                label.padding = unit(0.4, "lines")) +
  
  scale_fill_manual(values = c("R1"="#7fcdbb", "QF"="#41b6c4", "SF"="#2c7fb8", "Final"="#253494")) +
  scale_x_continuous(limits = c(0.8, 4.2), breaks = 1:4, labels = c("Round 1", "Quarterfinals", "Semifinals", "Championship")) +
  scale_y_continuous(limits = c(0, 9)) +
  theme_void() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 12, face = "bold", vjust = -1),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    plot.margin = margin(20, 20, 20, 20)
  ) +
  labs(title = "2024 Playoff Simulation",
       subtitle = "Glickman Model based Simulation produces the 100% correct bracket for 2024 playoffs. \nSim represents the simulated scoreline with the model confidence probability. Act represents the actual score.")

print(playoff_sim)

ggsave(
  filename = "playoff_sim.png",
  plot = playoff_sim,
  width = 12,       # Width
  height = 8,       # Height
  units = "in",     # Units: "in", "cm", "mm", or "px"
  dpi = 300         # Resolution (300 is standard for print/high-quality)
)



# 4-team Playoff Comparison

library(tidyverse)
library(rstan)

# -----------------------------------------------------------------------------
# 1. SETUP: Load Data and Model
# -----------------------------------------------------------------------------
# Load the history file you just created
if(file.exists("cfp_history.csv")) {
  cfp_history <- read.csv("cfp_history.csv", stringsAsFactors = FALSE)
} else {
  stop("Please create the 'cfp_history.csv' file using the previous script first.")
}

# Ensure model samples are loaded
if (!exists("posterior_samples")) {
  if (exists("fit")) {
    posterior_samples <- as.data.frame(fit)
  } else {
    stop("Please load your model: fit <- readRDS('fbs_ratings_model.rds')")
  }
}

# Get Model Metadata
# We assume the model was trained on seasons starting from 'min_year'
# (e.g., if you trained on 2015-2024, min_year is 2015)
# We try to detect this, or you can set it manually: min_year <- 2015
if (exists("model_data")) {
  min_year <- min(model_data$season)
} else {
  # Fallback: Assume the max season in history matches max season in model
  # This is a guess; best to ensure 'model_data' is in memory
  model_max_idx <- max(as.numeric(str_extract(names(posterior_samples), "(?<=thetas\\[)\\d+")), na.rm=TRUE)
  min_year <- 2024 - model_max_idx + 1 
  warning(paste("Assuming model start year is", min_year))
}

# -----------------------------------------------------------------------------
# 2. HELPER: Get Rating for Specific Year
# -----------------------------------------------------------------------------
get_team_rating <- function(team_name, year) {
  # 1. Convert Year to Index
  s_idx <- year - min_year + 1
  
  # Check if year is valid in our model
  if (s_idx < 1) return(NA) 
  
  # 2. Find Team ID
  t_row <- team_map |> filter(team == team_name)
  if (nrow(t_row) == 0) return(NA)
  t_id <- t_row$team_id
  
  # 3. Extract Posterior Samples
  col_name <- paste0("thetas[", s_idx, ",", t_id, "]")
  if (!col_name %in% names(posterior_samples)) return(NA)
  
  return(posterior_samples[[col_name]]) # Return full vector of samples
}

# -----------------------------------------------------------------------------
# 3. SIMULATION LOOP
# -----------------------------------------------------------------------------
results_log <- list()
sigma_games <- mean(posterior_samples$sigma_games)

message("Simulating historical matchups...")

for (i in 1:nrow(cfp_history)) {
  row <- cfp_history[i, ]
  yr <- row$Season
  
  # --- SEMIFINAL ---
  # Actual Matchup
  team_a <- row$Team
  team_b <- row$Semifinal.Opponent
  actual_winner <- ifelse(row$Semifinal.Result == "Win", team_a, team_b)
  
  # Get Ratings (Full posterior distributions)
  rat_a <- get_team_rating(team_a, yr)
  rat_b <- get_team_rating(team_b, yr)
  
  if (!is.null(rat_a) && !is.null(rat_b) && !any(is.na(rat_a))) {
    # Simulate Neutral Site Game (Vectorized subtraction of 4000 samples)
    # Difference = Team A - Team B
    diffs <- rat_a - rat_b
    
    # Probability A wins
    # We add noise (rnorm) to each sample to simulate the game engine
    sim_outcomes <- rnorm(length(diffs), mean = diffs, sd = sigma_games)
    prob_a <- mean(sim_outcomes > 0)
    
    # Did the model predict the correct winner? (>50%)
    pred_winner <- ifelse(prob_a >= 0.5, team_a, team_b)
    is_correct <- pred_winner == actual_winner
    prob_of_actual <- ifelse(actual_winner == team_a, prob_a, 1 - prob_a)
    
    # Store Semi Result
    results_log[[length(results_log) + 1]] <- tibble(
      Season = yr, Round = "Semi", 
      Matchup = paste(team_a, "vs", team_b),
      Actual_Winner = actual_winner,
      Model_Pick = pred_winner,
      Model_Conf = ifelse(pred_winner == team_a, prob_a, 1 - prob_a),
      Correct = is_correct
    )
  }
  
  # --- CHAMPIONSHIP (Only calculate once per season) ---
  # We check if this row is the Champion to avoid duplicates
  if (row$Final.Status == "Champion") {
    champ_opp <- row$Championship.Opponent
    
    # Get Ratings
    rat_champ <- get_team_rating(row$Team, yr)
    rat_opp   <- get_team_rating(champ_opp, yr)
    
    if (!is.null(rat_champ) && !is.null(rat_opp) && !any(is.na(rat_champ))) {
      diffs_c <- rat_champ - rat_opp
      sim_outcomes_c <- rnorm(length(diffs_c), mean = diffs_c, sd = sigma_games)
      prob_champ <- mean(sim_outcomes_c > 0)
      
      pred_winner_c <- ifelse(prob_champ >= 0.5, row$Team, champ_opp)
      is_correct_c <- pred_winner_c == row$Team
      
      results_log[[length(results_log) + 1]] <- tibble(
        Season = yr, Round = "Final", 
        Matchup = paste(row$Team, "vs", champ_opp),
        Actual_Winner = row$Team,
        Model_Pick = pred_winner_c,
        Model_Conf = ifelse(pred_winner_c == row$Team, prob_champ, 1 - prob_champ),
        Correct = is_correct_c
      )
    }
  }
}

# -----------------------------------------------------------------------------
# 4. RESULTS ANALYSIS
# -----------------------------------------------------------------------------
final_comparison <- bind_rows(results_log)

# Display Table
print(final_comparison |> arrange(desc(Season), Round), n = 30)

# Calculate Accuracy
accuracy <- final_comparison |>
  summarise(
    Total_Games = n(),
    Correct_Preds = sum(Correct),
    Accuracy = (mean(Correct))
  )

print("--- MODEL HISTORICAL ACCURACY ---")
print(accuracy)

# Show Biggest Upsets (Where model was most confident but WRONG)
upsets <- final_comparison |>
  filter(Correct == FALSE) |>
  arrange(desc(Model_Conf)) |>
  select(Season, Round, Matchup, Actual_Winner, Model_Pick, Model_Conf)

if(nrow(upsets) > 0) {
  print("--- BIGGEST MODEL MISSES (UPSETS) ---")
  print(head(upsets))
}



library(tidyverse)
library(rstan)
library(stringr) # For text parsing

# -----------------------------------------------------------------------------
# 1. HELPER: Sort Matchups Alphabetically
# -----------------------------------------------------------------------------
# This ensures "Alabama vs Michigan" and "Michigan vs Alabama" are treated as the same game
get_matchup_id <- function(t1, t2) {
  sorted <- sort(c(t1, t2))
  paste(sorted[1], "vs", sorted[2])
}

# -----------------------------------------------------------------------------
# 2. HELPER: Parse Score Strings
# -----------------------------------------------------------------------------
# Converts "34-13" or "27-20 (OT)" into numeric scores
parse_score <- function(score_str) {
  # Extract all numbers
  nums <- as.numeric(unlist(str_extract_all(score_str, "\\d+")))
  if(length(nums) >= 2) {
    return(list(w_score = nums[1], l_score = nums[2], diff = abs(nums[1] - nums[2])))
  }
  return(list(w_score = NA, l_score = NA, diff = NA))
}

# -----------------------------------------------------------------------------
# 3. SETUP & DATA LOADING
# -----------------------------------------------------------------------------
# Load Data
if(file.exists("cfp_history.csv")) {
  cfp_history <- read.csv("cfp_history.csv", stringsAsFactors = FALSE)
} else {
  stop("Please create 'cfp_history.csv' first.")
}

# Load Model
if (!exists("posterior_samples")) {
  if (exists("fit")) {
    posterior_samples <- as.data.frame(fit)
  } else {
    stop("Please load your model: fit <- readRDS('fbs_ratings_model.rds')")
  }
}

# Determine Model Start Year (Approximate)
# (Assuming your model ends in 2024 and covers the years in the CSV)
model_max_idx <- max(as.numeric(str_extract(names(posterior_samples), "(?<=thetas\\[)\\d+")), na.rm=TRUE)
min_year <- 2024 - model_max_idx + 1

# Rating Getter Function
get_team_rating <- function(team_name, year) {
  s_idx <- year - min_year + 1
  if (s_idx < 1) return(NA)
  t_row <- team_map |> filter(team == team_name)
  if (nrow(t_row) == 0) return(NA)
  t_id <- t_row$team_id
  col_name <- paste0("thetas[", s_idx, ",", t_id, "]")
  if (!col_name %in% names(posterior_samples)) return(NA)
  return(posterior_samples[[col_name]])
}

# -----------------------------------------------------------------------------
# 4. SIMULATION LOOP (With Scores)
# -----------------------------------------------------------------------------
results_log <- list()
sigma_games <- mean(posterior_samples$sigma_games)

message("Simulating matchups and extracting scores...")

for (i in 1:nrow(cfp_history)) {
  row <- cfp_history[i, ]
  yr <- row$Season
  
  # --- PROCESS SEMIFINAL ---
  t1 <- row$Team
  t2 <- row$Semifinal.Opponent
  
  # Parse Actual Result
  actual_score_str <- row$Semifinal.Score
  parsed <- parse_score(actual_score_str)
  actual_winner <- ifelse(row$Semifinal.Result == "Win", t1, t2)
  
  # Get Ratings & Simulate
  rat_1 <- get_team_rating(t1, yr)
  rat_2 <- get_team_rating(t2, yr)
  
  if (!is.null(rat_1) && !is.null(rat_2) && !any(is.na(rat_1))) {
    # Predicted Difference (Team 1 - Team 2)
    diffs <- rat_1 - rat_2
    
    # Model Metrics
    pred_margin <- mean(diffs) # Positive means T1 wins, Negative means T2 wins
    prob_t1 <- mean((diffs + rnorm(length(diffs), 0, sigma_games)) > 0)
    
    # Determine Model Pick
    model_pick <- ifelse(prob_t1 >= 0.5, t1, t2)
    model_conf <- ifelse(model_pick == t1, prob_t1, 1 - prob_t1)
    
    # Store Result (with Matchup ID for de-duping later)
    results_log[[length(results_log) + 1]] <- tibble(
      Season = yr,
      Round = "Semi",
      Matchup_ID = get_matchup_id(t1, t2), # Unique ID
      Matchup = paste(t1, "vs", t2),
      Actual_Winner = actual_winner,
      Actual_Score = actual_score_str,
      Actual_Margin = parsed$diff,
      Model_Pick = model_pick,
      Pred_Margin = round(abs(pred_margin), 1), # Absolute margin
      Model_Conf = model_conf,
      Correct = (model_pick == actual_winner)
    )
  }
  
  # --- PROCESS CHAMPIONSHIP (Only for rows with 'Champion') ---
  if (row$Final.Status == "Champion") {
    t_champ <- row$Team
    t_opp <- row$Championship.Opponent
    
    # Parse Actual Result
    actual_score_str_c <- row$Championship.Score
    parsed_c <- parse_score(actual_score_str_c)
    
    # Get Ratings & Simulate
    rat_c <- get_team_rating(t_champ, yr)
    rat_o <- get_team_rating(t_opp, yr)
    
    if (!is.null(rat_c) && !is.null(rat_o) && !any(is.na(rat_c))) {
      diffs_c <- rat_c - rat_o
      pred_margin_c <- mean(diffs_c)
      prob_c <- mean((diffs_c + rnorm(length(diffs_c), 0, sigma_games)) > 0)
      
      model_pick_c <- ifelse(prob_c >= 0.5, t_champ, t_opp)
      model_conf_c <- ifelse(model_pick_c == t_champ, prob_c, 1 - prob_c)
      
      results_log[[length(results_log) + 1]] <- tibble(
        Season = yr,
        Round = "Final",
        Matchup_ID = get_matchup_id(t_champ, t_opp),
        Matchup = paste(t_champ, "vs", t_opp),
        Actual_Winner = t_champ,
        Actual_Score = actual_score_str_c,
        Actual_Margin = parsed_c$diff,
        Model_Pick = model_pick_c,
        Pred_Margin = round(abs(pred_margin_c), 1),
        Model_Conf = model_conf_c,
        Correct = (model_pick_c == t_champ)
      )
    }
  }
}

# -----------------------------------------------------------------------------
# 5. CLEAN AND DISPLAY RESULTS
# -----------------------------------------------------------------------------
# Combine and Remove Duplicates
final_table <- bind_rows(results_log) |>
  distinct(Season, Round, Matchup_ID, .keep_all = TRUE) |> # The Magic Step
  select(-Matchup_ID) |> # Remove the helper ID column
  arrange(desc(Season), desc(Round))

# Print Top of Table
print(final_table, n = 20)

# Accuracy Check
accuracy <- final_table |>
  summarise(
    Games = n(),
    #Correct = sum(Correct),
    Accuracy = (mean(Correct)),
    Avg_Error = mean(abs(Actual_Margin - Pred_Margin), na.rm=TRUE)
  )

print("--- MODEL PERFORMANCE ---")
print(accuracy)

# Compare Margins (Did the model predict close games correctly?)
close_games <- final_table |>
  filter(Actual_Margin <= 7) |>
  select(Season, Matchup, Actual_Score, Model_Pick, Model_Conf)

if(nrow(close_games) > 0) {
  print("--- PERFORMANCE IN ONE-SCORE GAMES ---")
  print(head(close_games))
}


# CFP Playoff history with Team RAtings & RANKS

library(tidyverse)
library(rstan)

# -----------------------------------------------------------------------------
# 1. SETUP: Load Data and Model
# -----------------------------------------------------------------------------
# Load History
if(file.exists("cfp_history.csv")) {
  cfp_history <- read.csv("cfp_history.csv", stringsAsFactors = FALSE)
} else {
  stop("Please create 'cfp_history.csv' first.")
}

# Load Model Samples
if (!exists("posterior_samples")) {
  if (exists("fit")) {
    posterior_samples <- as.data.frame(fit)
  } else {
    stop("Please load your model: fit <- readRDS('fbs_ratings_model.rds')")
  }
}

# Determine Model Start Year
# We assume the last season in the model corresponds to 2024
model_max_idx <- max(as.numeric(str_extract(names(posterior_samples), "(?<=thetas\\[)\\d+")), na.rm=TRUE)
min_year <- 2024 - model_max_idx + 1
message(paste("Model Start Year determined as:", min_year))

# -----------------------------------------------------------------------------
# 2. PRE-CALCULATE RATINGS & RANKS FOR ALL SEASONS
# -----------------------------------------------------------------------------
# To be efficient, we calculate the entire league's standings for each year first,
# then we just look up the specific playoff teams.

message("Calculating annual rankings for all FBS teams...")

# Get unique seasons from the history file
req_seasons <- unique(cfp_history$Season)
season_rankings_list <- list()

for (yr in req_seasons) {
  s_idx <- yr - min_year + 1
  
  # Skip years not in model
  if (s_idx < 1 || s_idx > model_max_idx) next
  
  # 1. Find all theta columns for this season: "thetas[s_idx, team_id]"
  pattern <- paste0("thetas\\[", s_idx, ",")
  cols <- grep(pattern, names(posterior_samples), value = TRUE)
  
  if (length(cols) > 0) {
    # 2. Extract Team IDs from column names
    col_team_ids <- as.numeric(str_extract(cols, "(?<=,)\\d+"))
    
    # 3. Calculate Stats for EVERY team in that season
    # (Mean, Lower 2.5%, Upper 97.5%)
    means <- colMeans(posterior_samples[, cols])
    lower <- apply(posterior_samples[, cols], 2, quantile, probs = 0.025)
    upper <- apply(posterior_samples[, cols], 2, quantile, probs = 0.975)
    
    # 4. Create a Season Leaderboard
    season_df <- tibble(
      Season = yr,
      Team_ID = col_team_ids,
      Rating = means,
      Rating_Lower = lower,
      Rating_Upper = upper
    ) |>
      # Map ID to Name
      left_join(team_map, by = c("Team_ID" = "team_id")) |>
      rename(Team_Name = team) |>
      # Rank by Rating (Highest is #1)
      arrange(desc(Rating)) |>
      mutate(Natl_Rank = row_number()) |>
      select(Season, Team_Name, Natl_Rank, Rating, Rating_Lower, Rating_Upper)
    
    season_rankings_list[[as.character(yr)]] <- season_df
  }
}

# Combine all seasons into one reference table
all_rankings <- bind_rows(season_rankings_list)

# -----------------------------------------------------------------------------
# 3. MERGE WITH CFP HISTORY
# -----------------------------------------------------------------------------
message("Merging ratings into CFP History...")

cfp_updated <- cfp_history |>
  # Join for the Primary Team
  left_join(all_rankings, by = c("Season", "Team" = "Team_Name"))

# -----------------------------------------------------------------------------
# 4. VIEW AND SAVE RESULTS
# -----------------------------------------------------------------------------
# Format the columns for readability
cfp_final <- cfp_updated |>
  mutate(
    Rating = round(Rating, 2),
    Rating_Lower = round(Rating_Lower, 2),
    Rating_Upper = round(Rating_Upper, 2),
    # Create a pretty string for the CI: "[Lower, Upper]"
    Rating_CI = paste0("[", Rating_Lower, ", ", Rating_Upper, "]")
  ) |>
  select(
    Season, Seed, Team, Natl_Rank, Rating, Rating_CI, 
    Final.Status, everything(), -Rating_Lower, -Rating_Upper
  )

# Display Top Results
print(head(cfp_final, 15))

# Save to CSV
write.csv(cfp_final, "cfp_history_with_ratings.csv", row.names = FALSE)
message("File 'cfp_history_with_ratings.csv' saved successfully.")

# Bactesting 4-team playoff results

library(tidyverse)
library(gt)
library(gtExtras)

# -----------------------------------------------------------------------------
# 1. LOAD DATA
# -----------------------------------------------------------------------------
if(file.exists("cfp_history_with_ratings.csv")) {
  history_df <- read.csv("cfp_history_with_ratings.csv", stringsAsFactors = FALSE)
} else {
  stop("Please ensure 'cfp_history_with_ratings.csv' is in your directory.")
}

# -----------------------------------------------------------------------------
# 2. PREPARE TABLE DATA
# -----------------------------------------------------------------------------
display_df <- history_df |>
  # Select and Rename columns
  select(
    Season,
    Team,
    `CFP Rank` = Seed,      # Rename Seed to CFP Rank
    `Model Rank` = Natl_Rank, # Rename Natl_Rank to Model Rank
    `Final Status` = Final.Status
  ) |>
  # Sort for readability
  arrange(desc(Season), `CFP Rank`)

# -----------------------------------------------------------------------------
# 3. CREATE GT TABLE
# -----------------------------------------------------------------------------
final_table <- display_df |>
  gt() |>
  
  # A. Header
  tab_header(
    title = md("**CFP History: Committee vs. Model**"),
    subtitle = "Green rows indicate teams that were Top 4 in BOTH rankings."
  ) |>
  
  # B. Conditional Formatting (Green Rows)
  # Condition: CFP Rank <= 4 AND Model Rank <= 4
  tab_style(
    style = list(
      cell_fill(color = "#d4edda"), # Light Green Background
      cell_text(color = "#155724", weight = "bold") # Dark Green Text
    ),
    locations = cells_body(
      rows = `CFP Rank` <= 4 & `Model Rank` <= 4
    )
  ) |>
  
  # C. Highlight "Non-Consensus" (Optional but helpful context)
  # Teams that the model thought were outside the Top 4 (e.g., Rank > 4)
  tab_style(
    style = list(
      cell_text(color = "#721c24", weight = "bold") # Red Text
    ),
    locations = cells_body(
      columns = `Model Rank`,
      rows = `Model Rank` > 4
    )
  ) |>
  
  # D. Theme and Formatting
  gt_theme_nytimes() |>
  cols_align(
    align = "center",
    columns = c(Season, `CFP Rank`, `Model Rank`)
  ) |>
  tab_options(
    table.font.size = 14,
    data_row.padding = px(6)
  )

# -----------------------------------------------------------------------------
# 4. DISPLAY
# -----------------------------------------------------------------------------
print(final_table)

# Optional: Save
gtsave(final_table, "cfp_4-team_consensus_history.html")
