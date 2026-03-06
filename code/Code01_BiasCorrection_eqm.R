# Empirical quantile mapping bias correction from https://zenodo.org/records/17208927
rm(list=ls(all=TRUE)) ; cat('\014') ; gc()

library(tidyverse)

################################################################################
# Specify climate model options
co2.exp = "abrupt-4xCO2"
model.name = "ACCESS-CM2"
site.ID = "11342000"

path.root = getwd()

################################################################################
# EQM for individual seasons
names.season <- c("DJF","MAM","JJA","SON")
n.season <- length(names.season)

df.results = NULL

# Read raw GCM output (Basin and season averaged precipitation and temperature)
df.model.t <- read.csv(paste0(path.root, "/data/Input00_ACCESS-CM2_abrupt-4xCO2_Basin_Season_Average_11342000.csv"))

# Read raw GCM historical (Basin and season averaged precipitation and temperature)
df.model.ref.t <- read.csv(paste0(path.root, "/data/Input00_ACCESS-CM2_historical_Basin_Season_Average_11342000.csv"))

# Read PRISM observations (Basin and season averaged precipitation and temperature)
df.obs.t <- read.csv(paste0(path.root, "/data/Input00_Basin_Season_Average_PRISM_11342000.csv"))

# filter to study period
df.obs.t <- df.obs.t %>% filter(Year %in% 1948:2014)
df.model.ref.t <- df.model.ref.t %>% filter(Year %in% 1948:2014)

# last 30 years of study period
df.model.t$Year <- df.model.t$Year - min(df.model.t$Year)
yrs.en <- max(df.model.t$Year)
yrs.st <- max(df.model.t$Year) - 29
df.model.t <- df.model.t %>% filter(Year %in% yrs.st:yrs.en)

df.model.all.t <- rbind(df.model.ref.t %>% mutate(type="ref"),
                        df.model.t %>% mutate(type="exp"))
yr.whole = unique(df.model.all.t$Year)

df.bc.seasonal.t <- NULL
for(variable in c("PPT","TMEAN")){
  df.obs <- df.obs.t %>% filter(Variable == variable)
  df.model <- df.model.all.t %>% filter(Variable == variable)
  
  df.bc.seasonal <- data.frame(Year = yr.whole)
  
  for(isea in 1:4){
    season <- names.season[isea]
    
    df.o <- df.obs %>% dplyr::select(all_of(c("Year", season)))
    df.o <- df.o[complete.cases(df.o),]
    
    df.model.sea <- df.model %>% dplyr::select(all_of(c("Year", season, "type")))
    df.model.sea <- df.model.sea[complete.cases(df.model.sea),]
    df.model.ref <- df.model.sea %>% filter(type == "ref")
    
    # empirical quantile mapping
    o <- df.o[,2]
    p <- df.model.ref[,2]
    s <- df.model.sea[,2]     # s: modeled data for the whole period
    
    n.bins = 500
    qo <- quantile(o, prob = seq(1/n.bins, 1 - 1/n.bins, 1/n.bins), na.rm = TRUE)
    qp <- quantile(p, prob = seq(1/n.bins, 1 - 1/n.bins, 1/n.bins), na.rm = TRUE)
    
    p2o <- tryCatch(approxfun(qp, qo, method = "linear"),
                    error = function(e) "error")
    s.bc <- p2o(s)
    s.bc[which(s > max(qp, na.rm = TRUE))] <- s[which(s > max(qp, na.rm = TRUE))] + (qo[length(qo)] - qp[length(qo)])
    s.bc[which(s < min(qp, na.rm = TRUE))] <- s[which(s < min(qp, na.rm = TRUE))] + (qo[1] - qp[1])
    
    # If NA produced, replace with 0.
    if(any(is.na(s.bc))){
      s.bc[which(is.na(s.bc))] <- 0
    }
    
    # If the corrected precipitation value < 0, make them 0 (it is possible due to extrapolation.)
    if( variable == "pr" & any(s.bc < 0) ){
      s.bc[which(s.bc < 0)] <- 0
    }
    
    df.bc <- data.frame(Year = df.model.sea$Year, Value.mod.bc = round(s.bc,3))
    colnames(df.bc)[2] <- season
    df.bc.seasonal <- merge(x=df.bc.seasonal, y=df.bc, by = 'Year', all.x = TRUE)
  } # end season loop
  df.bc.seasonal.t <- rbind(df.bc.seasonal.t, df.bc.seasonal %>% add_column(Variable = variable))
} # end variable loop

df.bc.seasonal.t = merge(df.bc.seasonal.t, df.model.sea[,c("Year", "type")],
                              by="Year", all.x=TRUE)
df.bc.seasonal.t$Site.ID = site.ID
df.bc.seasonal.t = df.bc.seasonal.t %>% arrange(Variable)

write.table(df.bc.seasonal.t, paste0(path.root, "/data/Input01_",model.name,
                             "_",co2.exp,"_",site.ID,"_eqm.csv"), sep=",", row.names=FALSE)

