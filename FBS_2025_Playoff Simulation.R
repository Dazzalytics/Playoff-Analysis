# -----------------------------------------------------------------------------
# MASTER SCRIPT: 2025 CFP SIMULATION & ANALYSIS
# -----------------------------------------------------------------------------
# PREREQUISITES:
# Install packages if missing:
# install.packages(c("tidyverse", "cfbfastR", "rstan", "gt", "gtExtras", "ggtext", "scales"))

library(tidyverse)
library(cfbfastR)
library(rstan)
library(gt)
library(gtExtras)
library(ggtext)
library(scales)

# OPTIMIZATION: Use parallel processing for Stan
rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores())

# =============================================================================
# PART 1: DATA LOADING & PREPARATION (2015-2025)
# =============================================================================
message("\n>>> STEP 1: Fetching Regular Season Data (2015-2025)...")

target_seasons <- 2015:2025
raw_schedule <- cfbfastR::load_cfb_schedules(seasons = target_seasons)

# Filter for FBS vs FBS, Regular Season
model_data <- raw_schedule |>
  filter(home_division == "fbs" & away_division == "fbs") |>
  filter(season_type == "regular") |>
  filter(!is.na(home_points) & !is.na(away_points)) |>
  mutate(
    score_diff = home_points - away_points,
    is_neutral = ifelse(neutral_site == TRUE, 1, 0),
    # Create Season Index (1 to 11)
    season_index = season - min(season) + 1
  ) |>
  select(season, season_index, game_id, score_diff, home_team, away_team, is_neutral)

# Create Integer Map for Teams
all_teams <- unique(c(model_data$home_team, model_data$away_team))
team_map <- tibble(team = sort(all_teams)) |> mutate(team_id = row_number())

# Prepare Input Data for Stan
stan_input <- model_data |>
  left_join(team_map, by = c("home_team" = "team")) |> rename(home_id = team_id) |>
  left_join(team_map, by = c("away_team" = "team")) |> rename(away_id = team_id)

message(paste("Data Loaded:", nrow(stan_input), "games across", max(stan_input$season_index), "seasons."))

# =============================================================================
# PART 2: HIERARCHICAL HFA STAN MODEL
# =============================================================================
message("\n>>> STEP 2: Training Hierarchical HFA Model...")

stan_code_hfa <- "
data{
 int<lower=1> N_games; 
 int<lower=1> N_teams;
 int<lower=1> N_seasons;
 vector[N_games] y;
 int<lower=1> home_id[N_games];
 int<lower=1> away_id[N_games];
 int<lower=1> season[N_games];
 int<lower=0, upper=1> is_neutral[N_games];
}
parameters {
 matrix[N_seasons, N_teams] thetas;
 real<lower=0> sigma_games;
 real<lower=0> sigma_teams;
 real<lower=0> sigma_seasons;
 real<lower=0, upper=1> gamma;
 
 // HIERARCHICAL HFA PARAMETERS
 vector[N_teams] hfa_raw; 
 real mu_hfa;                  
 real<lower=0> sigma_hfa;      
}
transformed parameters {
 // Construct actual HFA vector
 vector[N_teams] hfa = mu_hfa + hfa_raw * sigma_hfa;
}
model {
 vector[N_games] mu;
 for(i in 1:N_games) {
   mu[i] = thetas[season[i], home_id[i]] - 
           thetas[season[i], away_id[i]] + 
           (hfa[home_id[i]] * (1 - is_neutral[i]));
 }
 y ~ normal(mu, sigma_games);
 
 // State Space Priors
 for(j in 1:N_teams) {
   thetas[1,j] ~ normal(0, sigma_teams);
   if(N_seasons > 1) {
     for(s in 2:N_seasons) {
       thetas[s,j] ~ normal(gamma * thetas[s-1,j], sigma_seasons);
     }
   }
 }
 
 // Hyperpriors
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
  N_games = nrow(stan_input),
  N_teams = nrow(team_map),
  N_seasons = max(stan_input$season_index),
  y = stan_input$score_diff,
  home_id = stan_input$home_id,
  away_id = stan_input$away_id,
  season = stan_input$season_index,
  is_neutral = stan_input$is_neutral
)

# Fit Model (High Iterations for stability with large dataset)
fit <- stan(
  model_code = stan_code_hfa, 
  data = stan_data, 
  chains = 4, 
  iter = 4000,    # Increased for 11 years of data
  warmup = 1000,
  control = list(adapt_delta = 0.95), # Prevent divergences
  seed = 123
)

message("Model Training Complete.")

# =============================================================================
# PART 3: EXTRACT RATINGS & CREATE CONSENSUS TABLE
# =============================================================================
message("\n>>> STEP 3: Generating Rankings & Consensus Table...")

posterior <- as.data.frame(fit)
latest_idx <- max(stan_input$season_index)

# Extract Ratings
theta_cols <- grep(paste0("thetas\\[", latest_idx, ","), names(posterior), value = TRUE)
col_ids <- as.numeric(str_extract(theta_cols, "(?<=,)\\d+"))

model_rankings <- tibble(
  Team_ID = col_ids,
  Rating_Mean = colMeans(posterior[, theta_cols]),
  Lower = apply(posterior[, theta_cols], 2, quantile, 0.025),
  Upper = apply(posterior[, theta_cols], 2, quantile, 0.975)
) |>
  left_join(team_map, by = c("Team_ID" = "team_id")) |>
  arrange(desc(Rating_Mean)) |>
  mutate(
    Model_Rank = row_number(),
    Rating_Val = round(Rating_Mean, 2),
    Rating_CI = paste0("[", round(Lower, 2), ", ", round(Upper, 2), "]")
  ) |>
  select(Team = team, Model_Rank, Rating_Val, Rating_CI)

# Define Official 2025 CFP Top 25 (Dec 7, 2025)
cfp_rankings <- tibble(
  CFP_Rank = 1:25,
  Team = c(
    "Indiana", "Ohio State", "Georgia", "Texas Tech", 
    "Oregon", "Ole Miss", "Texas A&M", "Oklahoma", 
    "Alabama", "Miami", "Notre Dame", "BYU", 
    "Texas", "Vanderbilt", "Utah", "USC", 
    "Arizona", "Michigan", "Virginia", "Tulane", 
    "Houston", "Georgia Tech", "Iowa", "James Madison", "North Texas"
  )
)

# Merge & Create Table
comparison_df <- cfp_rankings |>
  left_join(model_rankings, by = "Team") |>
  mutate(
    # Green if Top 12 in BOTH
    Match_Status = ifelse(CFP_Rank <= 12 & Model_Rank <= 12, "Match", "Mismatch"),
    Rank_Diff = Model_Rank - CFP_Rank
  )

final_table <- comparison_df |>
  gt() |>
  tab_header(
    title = md("**2025 CFP Final Rankings vs. HFA Model**"),
    subtitle = "Green indicates Consensus Top 12 status (Safe)."
  ) |>
  cols_label(
    CFP_Rank = "CFP Rank", Model_Rank = "Model Rank", Rating_Val = "Rating", Rating_CI = "95% CI"
  ) |>
  fmt_number(columns = Rating_Val, decimals = 2) |>
  sub_missing(missing_text = "--") |>
  # Green Consensus Row
  tab_style(
    style = list(cell_fill(color = "#d4edda"), cell_text(color = "#155724", weight = "bold")),
    locations = cells_body(rows = Match_Status == "Match")
  ) |>
  # Highlight Rating Heatmap
  gt_color_rows(Rating_Val, palette = "ggsci::blue_material") |>
  gt_theme_nytimes()

print(final_table)

# =============================================================================
# PART 4: SIMULATE 2025 PLAYOFF BRACKET
# =============================================================================
message("\n>>> STEP 4: Simulating 2025 Playoff...")

# Extract Helper Vectors for Simulation
team_ratings_vec <- model_rankings$Rating_Val
names(team_ratings_vec) <- model_rankings$Team

# Extract HFA vector
hfa_cols <- grep("hfa\\[", names(posterior), value = TRUE)
hfa_ids <- as.numeric(str_extract(hfa_cols, "\\d+"))
team_hfa_vec <- colMeans(posterior[, hfa_cols])
names(team_hfa_vec) <- team_map$team[match(hfa_ids, team_map$team_id)]

# Game Noise (Sigma)
game_noise <- mean(posterior$sigma_games)

# Define Bracket Seeds
seeds_2025 <- list(
  s1="Indiana", s2="Ohio State", s3="Georgia", s4="Texas Tech", # Byes
  g1=c("Oklahoma", "Alabama"),       # 8 vs 9
  g2=c("Oregon", "BYU"),             # 5 vs 12
  g3=c("Ole Miss", "Notre Dame"),    # 6 vs 11
  g4=c("Texas A&M", "Miami")         # 7 vs 10
)

# Simulation Function
simulate_game <- function(home, away, neutral, round_name, n_sims=10000) {
  r_h <- ifelse(home %in% names(team_ratings_vec), team_ratings_vec[home], 0)
  r_a <- ifelse(away %in% names(team_ratings_vec), team_ratings_vec[away], 0)
  adv <- ifelse(!neutral & home %in% names(team_hfa_vec), team_hfa_vec[home], 0)
  
  true_diff <- r_h - r_a + adv
  sim_results <- rnorm(n_sims, true_diff, game_noise)
  prob_h <- mean(sim_results > 0)
  
  winner <- ifelse(prob_h >= 0.5, home, away)
  loser <- ifelse(winner == home, away, home)
  win_prob <- ifelse(winner == home, prob_h, 1-prob_h)
  
  # Generate Score
  spread <- abs(round(true_diff, 1))
  total <- max(spread + 3, round(rnorm(1, 55, 10)))
  w_score <- round((total + spread)/2)
  l_score <- round((total - spread)/2)
  score_str <- paste0(w_score, "-", l_score)
  
  # Label Logic
  label <- paste0("<span style='color:black'><b>", winner, "</b></span> vs ", loser,
                  "<br>Sim: ", score_str, " (", percent(win_prob, 1), ")")
  
  return(tibble(Round=round_name, Winner=winner, Label=label))
}

# --- Execute Bracket ---
# Round 1 (Home Sites)
r1_1 <- simulate_game(seeds_2025$g1[1], seeds_2025$g1[2], FALSE, "R1")
r1_2 <- simulate_game(seeds_2025$g2[1], seeds_2025$g2[2], FALSE, "R1")
r1_3 <- simulate_game(seeds_2025$g3[1], seeds_2025$g3[2], FALSE, "R1")
r1_4 <- simulate_game(seeds_2025$g4[1], seeds_2025$g4[2], FALSE, "R1")

# Quarterfinals (Neutral)
qf_1 <- simulate_game(seeds_2025$s1, r1_1$Winner, TRUE, "QF")
qf_2 <- simulate_game(seeds_2025$s4, r1_2$Winner, TRUE, "QF")
qf_3 <- simulate_game(seeds_2025$s3, r1_3$Winner, TRUE, "QF")
qf_4 <- simulate_game(seeds_2025$s2, r1_4$Winner, TRUE, "QF")

# Semifinals (Neutral)
sf_1 <- simulate_game(qf_1$Winner, qf_2$Winner, TRUE, "SF")
sf_2 <- simulate_game(qf_3$Winner, qf_4$Winner, TRUE, "SF")

# Final (Neutral)
final <- simulate_game(sf_1$Winner, sf_2$Winner, TRUE, "Final")

# =============================================================================
# PART 5: BRACKET VISUALIZATION
# =============================================================================
message("\n>>> STEP 5: Creating Visualization...")

results_all <- bind_rows(r1_1, r1_2, r1_3, r1_4, qf_1, qf_2, qf_3, qf_4, sf_1, sf_2, final)

layout <- tibble(
  Round = c(rep("R1",4), rep("QF",4), rep("SF",2), "Final"),
  x = c(1,1,1,1, 2,2,2,2, 3,3, 4),
  y = c(7,3,5,1, 8,4,6,2, 6,2, 4)
) 
plot_data <- layout 
plot_data$Label <- results_all$Label
plot_data$Fill_Col <- results_all$Round

ggplot(plot_data, aes(x=x, y=y)) +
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
  
  # Boxes
  geom_richtext(aes(label=Label, fill=Fill_Col), 
                size=2.8, color="white", label.padding=unit(0.4,"lines")) +
  
  scale_fill_manual(values=c("R1"="#7fcdbb", "QF"="#41b6c4", "SF"="#2c7fb8", "Final"="#253494")) +
  scale_x_continuous(limits=c(0.8,4.2), breaks=1:4, labels=c("Round 1","Quarterfinals","Semifinals","Championship")) +
  scale_y_continuous(limits=c(0,9)) +
  theme_void() +
  theme(legend.position="none", plot.title=element_text(face="bold", hjust=0.5, size=16),
        axis.text.x=element_text(face="bold", size=12)) +
  labs(title="2025 Playoff Simulation Results")

message("Script Complete!")