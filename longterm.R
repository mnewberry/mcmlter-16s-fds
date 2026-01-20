suppressMessages(suppressWarnings(library(dplyr)))
suppressMessages(suppressWarnings(library(ggplot2)))


######################
# CTD
#####################
#downloaded directly from mcm.lternet.edu on 21 July 2025
LakeCTD <- read.csv("data/mcmlter-lake-ctd-20250218.csv")

LakeCTD$date_time<- as.Date(LakeCTD$date_time, format = "%m/%d/%y")

LakeCTD$depth_masl <- as.numeric(LakeCTD$depth_masl)

binsB = data.frame(
  midbin = seq(-1.25,66.25,by=2.5),
  lbb = seq(-2.5,65,by=2.5),
  ubb = seq(0,67.5,by=2.5))

LakeCTD <- LakeCTD %>%
  subset( location_name == "East Lake Bonney" |
            location_name == "West Lake Bonney" |
            location_name == "Lake Fryxell")%>%
  subset(#date_time >= "1994-01-01" &
    depth_masl != "NA" &
      ctd_conductivity_mscm!= "NA" &
      ctd_temp_c != "NA") %>%
  mutate(depth_bin = cut(depth_masl, breaks=with(binsB,union(lbb,ubb)),
                         ordered_result=TRUE))


# Calculate mean and standard deviation for each bin
summary_Conduct <- LakeCTD %>%
  group_by(depth_bin, location_name) %>%
  summarise(
    mean_conductivity = mean(ctd_conductivity_mscm),
    sd_conductivity = sd(ctd_conductivity_mscm),
    n = n()
  ) %>%
  ungroup() %>%
  mutate(
    xminC = mean_conductivity - sd_conductivity,
    xmaxC = mean_conductivity + sd_conductivity
  )

summary_Conduct$Diff_C <- ((summary_Conduct$xmaxC)-(summary_Conduct$xminC))

# Calculate mean and standard deviation for each bin
summary_Temp <- LakeCTD %>%
  group_by(depth_bin, location_name) %>%
  summarise(
    mean_temp = mean(ctd_temp_c),
    sd_temp = sd(ctd_temp_c),
    n = n()
  ) %>%
  ungroup() %>%
  mutate(
    xminT = mean_temp - sd_temp,
    xmaxT = mean_temp + sd_temp
  )

#how long are these error bars? Whats the average? do different lakes have tighter error bars? 
summary_Temp$Diff_T <- ((summary_Temp$xmaxT)-(summary_Temp$xminT))


summary_CTD <- merge(summary_Temp, summary_Conduct, by=c("depth_bin", "location_name"))





######################
# Fluoroprobe
#####################
#downloaded directly from mcm.lternet.edu on 21 July 2025
LakeFLU <- read.csv("data/mcmlter-lake-fluoroprobe-20251214.csv")
LakeLevel <- read.csv("data/mcmlter-lake-levels-20250421.csv")

LakeFLU$date_time<- as.Date(LakeFLU$date_sampled, format = "%Y-%m-%d")
LakeLevel$date_surveyed<- as.Date(LakeLevel$date_surveyed, format = "%Y-%m-%d")

LakeFLU$depth_m <- as.numeric(LakeFLU$depth_m)
LakeFLU <- LakeFLU[!is.na(LakeFLU$total_chlorophyll_ugl),]

# make east and west bonney both just lake bonney. they will always have the same lake level, but it is only ever measured at one location. 
LakeFLU <- LakeFLU %>%
  mutate(location_name_alt = case_when(
    location_name %in% c("East Lake Bonney", "West Lake Bonney") ~ "Lake Bonney",
    TRUE ~ location_name
  ))

LakeLevel <- LakeLevel %>%
  mutate(location_name_alt = case_when(
    location_name %in% c("East Lake Bonney", "West Lake Bonney") ~ "Lake Bonney",
    TRUE ~ location_name
  )) %>%
  mutate(location_name = NULL)

# add lake level into the fluoroprobe data
matched <- inner_join(LakeLevel, LakeFLU, by = c("location_name_alt"), relationship = "many-to-many") %>%
  filter(abs(as.numeric(date_surveyed - date_time)) <= 30) %>%
  mutate(date_diff = abs(as.numeric(date_surveyed - date_time)))

closest_matches <- matched %>%
  arrange(location_name_alt, date_diff) %>%
  group_by(location_name_alt, date_sampled) %>%
  slice_min(order_by = date_diff, n = 1, with_ties = FALSE) %>%
  ungroup() 

LakeFLU <- LakeFLU %>%
  left_join(
    closest_matches %>%
      select(location_name, date_sampled, lake_level_masl = lake_level_masl),
    by = c("location_name", "date_sampled")
  )



# calculate masl 
LakeFLU$depth_masl <- LakeFLU$lake_level_masl - LakeFLU$depth_m


binsB = data.frame(
  midbin = seq(-1.25,66.25,by=2.5),
  lbb = seq(-2.5,65,by=2.5),
  ubb = seq(0,67.5,by=2.5))

LakeFLU2 <- LakeFLU %>%
  subset( location_name == "East Lake Bonney" |
            location_name == "West Lake Bonney" |
            location_name == "Lake Fryxell")%>%
  subset(depth_masl != "NA" ) %>%
  mutate(depth_bin = cut(depth_masl, breaks=with(binsB,union(lbb,ubb)), ordered_result=TRUE))


# Calculate mean and standard deviation for each bin
summary_FLU <- LakeFLU2 %>%
  group_by(depth_bin, location_name) %>%
  summarise(
    mean_F = mean(total_chlorophyll_ugl),
    sd_F = sd(total_chlorophyll_ugl),
    n = n()
  ) %>%
  ungroup() %>%
  mutate(
    xminF = mean_F - sd_F,
    xmaxF = mean_F + sd_F
  )

summary_FLU$Diff_F <- ((summary_FLU$xmaxF)-(summary_FLU$xminF))



######################
# MERGE TOGETHER 
#####################

summary_All <- merge(summary_FLU, summary_CTD,by=c("depth_bin", "location_name"))
binsB$depth_bin = with(binsB, cut(midbin,breaks=union(lbb,ubb)),
                       ordered_result=TRUE)
summary_All = merge(summary_All,binsB)



