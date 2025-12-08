### PLAYOFF PLOTS 


# Loading packages
library(tidyverse)
library(MASS)
library(gtools)

## Theme ##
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


##  ## ----------------

# Now we consider a scenario where strengths are $s_1 > s_2 > s_3 > s_4$ 
# following uniform distributions of non-overlapping support.

s_1 <- runif(1000000, 0.9,1)
s_2 <- runif(1000000,0.75,0.85)
s_3 <- runif(1000000,0.6,0.7)
s_4 <- runif(1000000,0.5,0.575)

p_12 <- s_1/(s_1+s_2)
p_13 <- s_1/(s_1+s_3)
p_14 <- s_1/(s_1+s_4)
p_23 <- s_2/(s_2+s_3)
p_24 <- s_2/(s_2+s_4)
p_34 <- s_3/(s_3+s_4)

p_21 <- 1-p_12
p_31 <- 1-p_13
p_41 <- 1-p_14
p_32 <- 1-p_23
p_42 <- 1-p_24
p_43 <- 1-p_34

q1A <-  p_14*(p_23*p_12 + p_32*p_13)
q1P <-  p_12*p_34*p_23*p_12+p_12*p_34*p_32*p_13+p_12*p_43*p_24*p_12+p_12*p_43*p_42*p_14+p_21*p_34*p_13*p_12+p_21*p_43*p_14*p_12
q1B <- p_12*(p_34*p_13 + p_43*p_14)
q1C <-  p_13*(p_24*p_12 + p_42*p_14)

df1 = data.frame(
  prob = c(q1A,q1B, q1C, q1P),
  draw = c(rep("A", 1000000), rep("B", 1000000),rep("C", 1000000),rep("Page Playoff", 1000000)),
  strength = s_1
)

q2A <-  p_23*(p_14*p_21 + p_41*p_24)
q2B <- p_21*(p_34*p_23 + p_43*p_24)
q2C <-  p_24*(p_13*p_21 + p_31*p_23)

q2P <-  p_21*p_34*p_13*p_21 + p_21* p_34*p_31*p_23 + p_21*p_43*p_41*p_24+ p_21*p_43*p_14*p_21 + p_12*p_34 *p_23*p_21 + p_12*p_43*p_24*p_21

df2 = data.frame(
  prob = c(q2A,q2B, q2C, q2P),
  draw = c(rep("A", 1000000), rep("B", 1000000),rep("C", 1000000),rep("Page Playoff", 1000000)),
  strength = s_2
)

q3A <-  p_32*(p_14*p_31 + p_41*p_34)
q3B <- p_34*(p_12*p_31 + p_21*p_32)
q3C <-  p_31*(p_24*p_32 + p_42*p_34)

q3P <-  p_21*p_34*p_31*p_32 + p_12*p_34*p_32*p_31

df3 = data.frame(
  prob = c(q3A,q3B, q3C, q3P),
  draw = c(rep("A", 1000000), rep("B", 1000000),rep("C", 1000000),rep("Page Playoff", 1000000)),
  strength = s_3
)


q4A <-  p_41*(p_23*p_42 + p_32*p_43)
q4B <- p_43*(p_12*p_41 + p_21*p_42)
q4C <-  p_42*(p_13*p_41 + p_31*p_43)

q4P <-  p_21*p_43*p_41*p_42 + p_12*p_43*p_42*p_41

df4 = data.frame(
  prob = c(q4A,q4B, q4C, q4P),
  draw = c(rep("A", 1000000), rep("B", 1000000),rep("C", 1000000),rep("Page Playoff", 1000000)),
  strength = s_4
)

df <- rbind(df1 %>% mutate(rank = "1"), 
            df2 %>% mutate(rank = "2"),
            df3 %>% mutate(rank = "3"),
            df4 %>% mutate(rank = "4"))

df %>% 
  filter(rank %in% c("1", "2")) %>% 
  filter(draw %in% c("A", "Page Playoff")) %>% 
  summarise( count21 = sum((rank == "2")))


dftest <- tibble(
  draw = c("A", "A", "B", "B", "C", "C"),
  rank = c("1", "2", "1", "2", "1", "2"),
  prob = c(0.8, 0.9, 0.7, 0.6, 0.5, 0.8),      # Example probabilities
  strength = c(10, 12, 15, 11, 20, 25)         # Example strengths
)
## RAnk 2 better than rank 1 
# 1. Generate a Simulation ID
# We group by draw and rank, so the first time we see them it's Sim 1, second is Sim 2, etc.
processed_df <- df |>
  filter(rank %in% c("1", "2")) |>
  group_by(draw, rank) |>
  mutate(sim_id = row_number()) |> 
  ungroup()

# 2. Pivot and Filter
result <- processed_df |>
  pivot_wider(
    id_cols = c(sim_id, draw),     # Group by Simulation AND Draw
    names_from = rank,
    values_from = c(prob, strength)
  ) |>
  filter(strength_2 > strength_1 & prob_2 > prob_1)

# 3. Get the count
print(paste("Count:", nrow(result)))

length(df$prob[df$rank == "2" & df$strength ] > df$prob[df$rank == "1"])*100/dim(df)[1]

df_mean <- df %>% 
  filter(draw %in% c("A", "Page Playoff")) %>% 
  group_by(draw,rank) %>% 
  summarise(meanval = mean(prob))

P_dis_plot <- df %>% 
  filter(draw %in% c("A", "Page Playoff")) %>% 
  ggplot(aes(x=prob, color=rank, fill= rank)) +
  #geom_histogram(fill="white", alpha=0.25, position="identity", binwidth = 0.001)
  geom_histogram(aes(y=..density..), position="identity", alpha=0.5, binwidth = 0.001)+
  geom_vline(data = df_mean, aes(xintercept = meanval, color = rank),
             linetype = "dashed", size = 1) +
  scale_color_brewer(palette="Dark2")+
  scale_fill_brewer(palette = "Set2") + 
  facet_wrap(~draw, ncol = 1) +
  labs(
    title = "Page Playoff System is Fair and Maximizes the Chance of Top Team Winning",
    subtitle = "Draw A is also fair but has smaller win probability, than Page playoff, for the top team. \nA million tournament simulations with distinct spaced out strengths and theorem conditions satisfied.",
    x = "Probability of winning the tournament"
  )+
  theme_538()

print(P_dis_plot)
ggsave(
  filename = "P_dis_plot.png",
  plot = P_dis_plot,
  width = 12,       # Width
  height = 8,       # Height
  units = "in",     # Units: "in", "cm", "mm", or "px"
  dpi = 300         # Resolution (300 is standard for print/high-quality)
)

# Now we consider a scenario where the strengths $s_i$ might ahve overlapping support, 
# meaning the assumptions on P won't be satisfied in general.

s_1 <- runif(1000000, 0.9,1)
s_2 <- runif(1000000,0.83,0.93)
s_3 <- runif(1000000,0.75,0.85)
s_4 <- runif(1000000,0.68,0.78)

p_12 <- s_1/(s_1+s_2)
p_13 <- s_1/(s_1+s_3)
p_14 <- s_1/(s_1+s_4)
p_23 <- s_2/(s_2+s_3)
p_24 <- s_2/(s_2+s_4)
p_34 <- s_3/(s_3+s_4)

p_21 <- 1-p_12
p_31 <- 1-p_13
p_41 <- 1-p_14
p_32 <- 1-p_23
p_42 <- 1-p_24
p_43 <- 1-p_34

q1A <-  p_14*(p_23*p_12 + p_32*p_13)
q1P <-  p_12*p_34*p_23*p_12+p_12*p_34*p_32*p_13+p_12*p_43*p_24*p_12+p_12*p_43*p_42*p_14+p_21*p_34*p_13*p_12+p_21*p_43*p_14*p_12
q1B <- p_12*(p_34*p_13 + p_43*p_14)
q1C <-  p_13*(p_24*p_12 + p_42*p_14)

df1 = data.frame(
  prob = c(q1A,q1B, q1C, q1P),
  draw = c(rep("A", 1000000), rep("B", 1000000),rep("C", 1000000),rep("Page Playoff", 1000000))
)

q2A <-  p_23*(p_14*p_21 + p_41*p_24)
q2B <- p_21*(p_34*p_23 + p_43*p_24)
q2C <-  p_24*(p_13*p_21 + p_31*p_23)

q2P <-  p_21*p_34*p_13*p_21 + p_21* p_34*p_31*p_23 + p_21*p_43*p_41*p_24+ p_21*p_43*p_14*p_21 + p_12*p_34 *p_23*p_21 + p_12*p_43*p_24*p_21

df2 = data.frame(
  prob = c(q2A,q2B, q2C, q2P),
  draw = c(rep("A", 1000000), rep("B", 1000000),rep("C", 1000000),rep("Page Playoff", 1000000))
)

q3A <-  p_32*(p_14*p_31 + p_41*p_34)
q3B <- p_34*(p_12*p_31 + p_21*p_32)
q3C <-  p_31*(p_24*p_32 + p_42*p_34)

q3P <-  p_21*p_34*p_31*p_32 + p_12*p_34*p_32*p_31

df3 = data.frame(
  prob = c(q3A,q3B, q3C, q3P),
  draw = c(rep("A", 1000000), rep("B", 1000000),rep("C", 1000000),rep("Page Playoff", 1000000))
)


q4A <-  p_41*(p_23*p_42 + p_32*p_43)
q4B <- p_43*(p_12*p_41 + p_21*p_42)
q4C <-  p_42*(p_13*p_41 + p_31*p_43)

q4P <-  p_21*p_43*p_41*p_42 + p_12*p_43*p_42*p_41

df4 = data.frame(
  prob = c(q4A,q4B, q4C, q4P),
  draw = c(rep("A", 1000000), rep("B", 1000000),rep("C", 1000000),rep("Page Playoff", 1000000))
)

df <- rbind(df1 %>% mutate(rank = "1"), 
            df2 %>% mutate(rank = "2"),
            df3 %>% mutate(rank = "3"),
            df4 %>% mutate(rank = "4"))




df_mean <- df %>% 
  filter(draw %in% c("A", "Page Playoff")) %>% 
  group_by(draw,rank) %>% 
  summarise(meanval = mean(prob))

P_overlap_plot <- df %>% 
  filter(draw %in% c("A", "Page Playoff")) %>% 
  ggplot(aes(x=prob, color=rank, fill= rank)) +
  #geom_histogram(fill="white", alpha=0.25, position="identity", binwidth = 0.001)
  geom_histogram(aes(y=..density..), position="identity", alpha=0.5, binwidth = 0.001)+
  geom_vline(data = df_mean, aes(xintercept = meanval, color = rank),
             linetype = "dashed", size = 1) +
  scale_color_brewer(palette="Dark2")+
  scale_fill_brewer(palette = "Set2") +
  facet_wrap(~draw, ncol =1) +
  labs(
    title = "Page Playoff System show Robustness",
    subtitle = "A million tournament simulations with overlapping team strengths. Note the overlap in win probability distributions.",
    x = "Probability of winning the tournament"
  ) +
  theme_538()

print(P_overlap_plot)

ggsave(
  filename = "P_overlap_plot.png",
  plot = P_overlap_plot,
  width = 12,       # Width
  height = 8,       # Height
  units = "in",     # Units: "in", "cm", "mm", or "px"
  dpi = 300         # Resolution (300 is standard for print/high-quality)
)


# CFP Playoff Plot for diff changes 

library(ggplot2)
library(tidyr)
library(dplyr)

# Create the data frame based on the CFP Results Table
cfp_data <- data.frame(
  Seed = rep(1:12, 3),
  Scenario = c(rep("2025-26", 12), 
               rep("2025-26 (No HA)", 12), 
               rep("2024-25", 12)),
  Probability = c(
    # 2025-26
    22.7, 18.5, 15.4, 12.4, 8.4, 6.7, 4.9, 3.9, 2.7, 2.0, 1.5, 1.0,
    # 2025-26 (w/o Home Advantage)
    22.4, 18.6, 15.3, 12.5, 8.5, 6.6, 4.9, 3.5, 2.9, 2.0, 1.7, 1.2,
    # 2024-25 (Conf Champs Bye)
    17.2, 10.5, 6.24, 3.1, 19.9, 14.7, 10.3, 6.8, 4.2, 3.2, 2.2, 1.4
  )
)

# Ensure 'Seed' is treated as a factor for discrete plotting if needed, 
# but keeping it numeric is often better for line plots.

playoff_heatmap <- ggplot(cfp_data, aes(x = factor(Seed), y = Scenario, fill = Probability)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(Probability, 1)), color = "black", size = 3.5) +
  #scale_fill_gradient(low = "white", high = "#3690c0") + # White to Blue gradient
  #scale_fill_gradient(low = "#E0F3F8", high = "#084594")+
  #scale_fill_gradient(low = "#f7f7f7", high = "firebrick") +
  #scale_fill_gradient(low = "#FFD700", high = "#4B0082")+
  scale_fill_gradient(low = "white", high = "#006d2c") +
  #scale_fill_gradient(low = "firebrick", high = "#3690c0") +
  labs(
    title = "Heatmap of Win Probabilities",
    x = "Seed",
    y = "Scenario",
    fill = "Prob (%)"
  ) +
  theme_minimal() +
  theme(axis.grid = element_blank()) +
  theme_538()

print(playoff_heatmap)
ggsave(
  filename = "playoff_heatmap.png",
  plot = playoff_heatmap,
  width = 12,       # Width
  height = 8,       # Height
  units = "in",     # Units: "in", "cm", "mm", or "px"
  dpi = 300         # Resolution (300 is standard for print/high-quality)
)
