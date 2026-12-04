### Control A 2019 example

```{r control-a-2019-example}

## to interpolate between two dates, we need to create empty rows
## for example, if we collected on 10/1 and 10/10 right now we only have those rows in our data set
## so we need to create rows from 10/2 . . . 10/9 and then interpolate between the 10/1 flux and 10/10 flux to fill in those rows
## we will use complete() to generate the non-measured intervening dates
## and then we will use zoo::na.approx() to interpolate

# Date example
test <- tibble(day = mdy(c("10/20/2021", "10/31/2021")),
               values = c(60, 97))
test %>% 
  complete(day = seq(min(day), max(day), by = "day")) %>% 
  mutate(values = na.approx(values))

# Examine: just the control 'A' trap in 2019
litter %>% 
  filter(Plot == "C", Trap == "A", year(Date_collected) == 2019, species == "Leaf_All") %>% 
  select(Plot, Trap, Date_collected, All_Leaf = value) ->
  litter_C_A_example

# Generate a sequence between first and last collection dates
days_wanted <- seq(from = min(litter_C_A_example$Date_collected), 
                   to = max(litter_C_A_example$Date_collected), 
                   by = "day")

# Just as an EXAMPLE Generate for the entire year NOT IDEAL as
# this hard-codes dates which we don't want to do
## days_wanted <- seq(from = ymd ("2019-01-01"), 
# to = ymd ("2019-12-31"), 
# by = "day")

# We want all days for all combinations of plot and trap

litter_C_A_example %>%
  complete(Plot, Trap, Date_collected = days_wanted) %>%
  mutate(All_Leaf = na.approx(All_Leaf, na.rm = FALSE)) ->
  litter_C_A_2019

# Visualize our example control A 2019 data

ggplot(litter_C_A_2019, aes(x = Date_collected, y = All_Leaf)) +
  geom_point()

```

### Control trap A over all years

```{r control-A-example}
## Control trap A over all years

litter %>% 
  filter(Plot == "C", Trap == "A", species == "Leaf_All") %>% 
  select(Plot, Trap, Date_collected, Year, All_Leaf = value) ->
  litter_C_A_allyears

# Compute the dates we want to complete()
days_wanted <- seq(from = min(litter_C_A_allyears$Date_collected, na.rm = TRUE), 
                   to = max(litter_C_A_allyears$Date_collected, na.rm = TRUE), 
                   by = "day")

# Estimate daily fluxes for all days of all years
litter_C_A_allyears %>%
  # complete the dataset, inserting missing dates
  complete(Plot, Trap, Date_collected = days_wanted) %>%
  # interpolate
  mutate(All_Leaf = na.approx(All_Leaf, na.rm = FALSE),
         # re-compute this, since we inserted new dates
         Year = year(Date_collected)) %>% 
  # compute cumulative flux for each year
  group_by(Year) %>% 
  mutate(All_Leaf_Cumulative = cumsum(All_Leaf)) ->
  litter_C_A_daily

ggplot(litter_C_A_daily, aes(x = Date_collected, y = All_Leaf)) + 
  geom_point(na.rm = TRUE) +
  ylab("Leaf Litter Flux (g/day)") +
  xlab("Date") +
  geom_vline(xintercept = ymd(paste0(2020:2025, "-01-01")), 
             color = "blue", linetype = 2)

ggplot(litter_C_A_daily, aes(x = yday(Date_collected),
                             y = All_Leaf_Cumulative, 
                             color = factor(Year))) +
  geom_point(na.rm = TRUE) 

```
