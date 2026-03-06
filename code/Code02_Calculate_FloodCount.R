# Estimating flood frequency under different CO2 experiments from https://zenodo.org/records/17208927
rm(list=ls(all=TRUE))

library(tidyverse)
library(gamlss)

################################################################################
# Specify climate model options
co2.exp = "abrupt-4xCO2"
model.name = "ACCESS-CM2"
site.ID = "11342000"

path.root = getwd()

################################################################################
# Flood Frequency by season
names.season = c("SON","DJF","MAM","JJA")
n.season <- length(names.season)

cov.conc <- c("prec.conc","temp.conc") # concurrent precipitation and temperature
cov.lag <- c("prec.lag","temp.lag") # preceding precipitation and temperature

# read bias-corrected climate predictor inputs
df.cov.t.all <- read.csv(paste0(path.root, "/data/Input01_ACCESS-CM2_abrupt-4xCO2_11342000_eqm.csv"))
df.cov.t <- df.cov.t.all %>% filter(type == "exp")

# read seasonal Poisson model parameters
df.par.all <- read.csv(paste0(path.root, "/data/Flood_Count_Parameters_11342000.csv"))

df.results = NULL

# Read GCM climate predictors
df.pr <- df.cov.t %>% filter(Variable == "PPT")
df.tas <- df.cov.t %>% filter(Variable == "TMEAN")

year.water <- df.pr$Year

# Convert predictor input to WATER YEAR base
for(ivar in 1:2){
  #ivar=1
  if(ivar == 1) df.var <- df.pr
  if(ivar == 2) df.var <- df.tas
  
  df.var.SON <- df.var %>% dplyr::select( tidyselect::all_of(c("Year","SON")) )
  df.var.SON$Year <- df.var.SON$Year + 1
  
  df.var.DJF <- df.var %>% dplyr::select( tidyselect::all_of(c("Year","DJF")) )
  df.var.MAM <- df.var %>% dplyr::select( tidyselect::all_of(c("Year","MAM")) )
  df.var.JJA <- df.var %>% dplyr::select( tidyselect::all_of(c("Year","JJA")) )
  
  df.var <- merge(merge(merge(df.var.SON, df.var.DJF, by="Year", all=TRUE),
                        df.var.MAM, by="Year", all=TRUE), df.var.JJA, by="Year", all=TRUE)
  
  if(ivar == 1) df.pr <- df.var
  if(ivar == 2) df.tas <- df.var
}

season.ini = "SON" # We assume that water year starts from SON

df.ts.t <- NULL
for(isea in 1:n.season){
  #isea=1
  season <- names.season[isea]
  if(season == "DJF") season.lag <- "SON"
  if(season == "MAM") season.lag <- "DJF"
  if(season == "JJA") season.lag <- "MAM"
  if(season == "SON") season.lag <- "JJA"
  
  df.par <- df.par.all %>% filter(Season == season)
  
  if( all(is.na(df.par[,-c(1:2)])) ){
    df.ts <- data.frame(Site.ID = site.ID, Water.year = year.water, Mu = 0, Count = 0) 
    df.ts.t <- rbind(df.ts.t, df.ts %>% add_column(.after = 'Site.ID', Season = season))
    next
  }
  
  # Combine predictors for season into dataframe
  df.input <- data.frame(Year = df.pr$Year)
  
  # Concurrent season predictors
  var.select <- c("Year",season)
  pr.con <- df.pr %>% dplyr::select( tidyselect::all_of(var.select) )
  df.input <- merge(x=df.input, y=pr.con, by="Year", all.x=TRUE)
  
  tas.con <- df.tas %>% dplyr::select( tidyselect::all_of(var.select) )
  df.input <- merge(x=df.input, y=tas.con, by="Year", all.x=TRUE)
  
  # Preceding season predictors
  var.select <- c("Year",season.lag)
  if(season != season.ini){
    pr.lag <- df.pr %>% dplyr::select( tidyselect::all_of(var.select) )
    df.input <- merge(x=df.input, y=pr.lag, by="Year", all.x=TRUE)
    
    tas.lag <- df.tas %>% dplyr::select( tidyselect::all_of(var.select) )
    df.input <- merge(x=df.input, y=tas.lag, by="Year", all.x=TRUE)
  }else if(season == season.ini){
    pr.lag <- df.pr %>% dplyr::select( tidyselect::all_of(var.select) )
    pr.lag$Year <- pr.lag$Year + 1
    df.input <- merge(x=df.input, y=pr.lag, by="Year", all.x=TRUE)
    
    tas.lag <- df.tas %>% dplyr::select( tidyselect::all_of(var.select) )
    tas.lag$Year <- tas.lag$Year + 1
    df.input <- merge(x=df.input, y=tas.lag, by="Year", all.x=TRUE)
  }
  colnames(df.input) <- c("Water.year",cov.conc,cov.lag)
  df.input = df.input[complete.cases(df.input),] # remove years with NA
  if( season == "SON" ) df.input <- df.input %>% filter(Water.year %in% year.water)
  
  # Fit parameters to GCM data
  mu.fitted <- exp(df.par$Mu_intercept +
                     df.par$Mu_prec.conc * df.input$prec.conc +
                     df.par$Mu_temp.conc * df.input$temp.conc +
                     df.par$Mu_prec.lag * df.input$prec.lag +
                     df.par$Mu_temp.lag * df.input$temp.lag)
  
  # obtain 50th quantiles
  ts.centiles <- gamlss.dist::qPO(p=0.5, mu=mu.fitted)
  
  df.ts <- data.frame(Site.ID = site.ID, Water.year = df.input$Water.year,
                      Mu = mu.fitted, Count = ts.centiles) 
  df.ts.t <- rbind(df.ts.t, df.ts %>% add_column(.after = 'Site.ID', Season = season))
}# end season loop

# Obtain annual flood count series
df.ts.annual.t <- NULL
n.yr <- length(year.water)
for(iyr in 1:n.yr){
  #iyr = 1
  df.ts <- df.ts.t %>% filter(Water.year == year.water[iyr])
  mu.annual <- sum(df.ts$Mu)
  if( mu.annual == 0 ){
    df.ts.annual <- data.frame(Site.ID = site.ID, Season = "Annual",
                               Water.year = year.water[iyr], Mu = 0, Count = 0) 
    df.ts.annual.t <- rbind(df.ts.annual.t, df.ts.annual)
    next
  }
  model.annual <- gamlss.dist::qPO(0.5, mu.annual)
  
  df.ts.annual <- data.frame(Site.ID = site.ID, Season = "Annual",
                             Water.year = year.water[iyr], Mu = mu.annual,
                             Count = model.annual)
  df.ts.annual.t <- rbind(df.ts.annual.t, df.ts.annual)
}
df.ts.t <- rbind(df.ts.t, df.ts.annual.t)

# save results
write.table(df.ts.t, paste0(path.root, "/data/Output01_Timeseries_FloodCounts_",model.name,
                             "_",co2.exp,"_",site.ID,".csv"), sep=",", row.names=FALSE)
