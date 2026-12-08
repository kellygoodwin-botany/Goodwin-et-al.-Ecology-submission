
###############################################################################################
#---------------------------------------------------------------------------------------------#
########-------------------------------- GOODWIN ET AL. -------------------------------########
#--------------------------------- ECOLOGY, 2026 SUBMISSION-----------------------------------#
###############################################################################################
# Author: Kelly Goodwin
# Date: 12/8/26


#---------------------------------------------------------------------------------------------#
########-------------------------------- LIBRARIES & FILES ----------------------------########
#---------------------------------------------------------------------------------------------#

#general
library(csv)
library(tidyverse)
library(dplyr)
library(tidyr)
library(remotes)

#stats
library(vegan)
library(betareg)
remotes::install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis")
library(pairwiseAdonis)

#figures
library(ggplot2)
library(ggordiplots)
library(ggrepel)
library(patchwork) #lets you combine common axes and legends, can't use ggsave with it

#mapping
library(httr2) # ArcGIS World Imagery service
library(sf)
library(png)
library(terra)


setwd("/Users/kellygoodwin/Desktop")

t_data <- read.csv("./Research/Chapter1/Data_alltrees_20250909.csv",
                   header=TRUE,
                   stringsAsFactors=FALSE)

stem_data_total <- read.csv("./Research/Chapter1/FDP1_Tree_for_Kelly.csv",
                            header=TRUE,
                            stringsAsFactors=FALSE)

#---------------------------------------------------------------------------------------------#
########------------------------------- INTERMEDIATE TABLES ---------------------------########
#---------------------------------------------------------------------------------------------#

#TABLES: FUNCTION CLEANS t_data 
Tables <- function (t_data) {
  ###CLEAN t_data
  t_data$quadrat <- as.character((t_data$quadrat))#setting quadrat to chr because it is listed as int
  t_data$sp_cover <- as.integer(t_data$sp_cover)#setting sp cover to int because it is chr
  t_data$dbh <- as.integer(t_data$dbh) #setting dbh to int because it is chr
  #rename unknowns to USDA plant codes/identified genus
  t_data[t_data=="Unknown1"] <- "POWH2"
  t_data[t_data=="Unknown2"] <- "CARO5"
  t_data[t_data=="Unknown3"] <- "POWH2"
  t_data[t_data=="Unknown5"] <- "POHU"
  t_data[t_data=="Unknown6"] <- "POCU3"
  t_data[t_data=="Unknown8"] <- "POSE"
  t_data[t_data=="Unknown10"] <- "POWH2"
  t_data[t_data=="PHHO"] <- "PHPU5" #Phlox pulvinata
  
  
  #since POWH2 used to be 3 unknowns, need to add up percent cover by species for each quadrat
  t_data_NA <- t_data[is.na(t_data$sp),]
  t_data_notNA <- t_data[!is.na(t_data$sp),]
  t_data_nNA <-aggregate(sp_cover~id+tree_sp+status+dbh+habitat+quadrat+sp+gc_litter+gc_wood+gc_soil+gc_rock+gc_root+gc_stem +ft_forb+ft_gram+
                           ft_shrub+ft_tree+ft_moss+date, t_data_notNA, FUN=sum) #only aggregate for non NA values
  t_data <- full_join(t_data_nNA, t_data_NA)
  return (t_data) }



#TABLES.SR: FUNCTION CREATES SPECIES RICHNESS TABLES
Tables.sr <- function(t_data) {
  #Species Richness by Quadrat: (ID, status, dbh, habitat, and quadrat)
  table.sp0quadrats <- (t_data[is.na(t_data$sp),])[,c("id","status", "dbh", "habitat", "quadrat", "date")]   #SP=NA
  table.sp0quadrats$sp <- 0 #setting sp (which will become sr) to 0 since NAs
  table.srquadrats_present <- aggregate(sp~ id+status+dbh+habitat+quadrat+date, t_data, FUN=length) #SP=present, finding how many species present per quadrat
  TABLE.srxquadrat <- rbind(table.sp0quadrats, table.srquadrats_present)  ##Combine SP=NA and SP=present tables
  str(TABLE.srxquadrat)
  TABLE.srxquadrat$sp <- as.integer(TABLE.srxquadrat$sp) #Editing structure: NA to 0, sp column name changed to sr
  TABLE.srxquadrat$dbh <- as.integer(TABLE.srxquadrat$dbh)
  colnames(TABLE.srxquadrat)[colnames(TABLE.srxquadrat) == "sp"] <- "sr" #changes column from sp to sr now that it's a count
  
  #Species Richness by Tree: (ID, status, dbh, and habitat)
  table.sptreepresent <- (t_data[!is.na(t_data$sp),])[,c("id","status","dbh", "habitat", "sp", "date")] #selects every line from t_data this isn't a SP=NA
  table.sptreeunique <- unique(table.sptreepresent) #selects unique species per tree
  TABLE.srxtree <- aggregate(sp ~ id+status+dbh+habitat+date, table.sptreeunique, FUN=length) #counts number of unique sp per tree
  TABLE.srxtree$dbh <- as.integer(TABLE.srxtree$dbh) #changes structure of dbh to integer
  colnames(TABLE.srxtree)[colnames(TABLE.srxtree)=="sp"] <- "sr" #changes column name from sp to sr since now a count
  assign("table.srxtree", TABLE.srxtree, envir=.GlobalEnv) #assigns SR x Tree to global environment
  return(TABLE.srxquadrat) }



#TABLES.PC: FUNCTION FOR PERCENT COVER TABLES
Tables.pc <- function(t_data) {
  #Percent Cover by Quadrat: (ID, status, dbh, and habitat)
  table.pc0quadrats <- (t_data[is.na(t_data$sp_cover),])[,c("id","status","dbh", "habitat", "quadrat","sp_cover", "date")]#sp_cover=NA table, with ID, status, dbh, habitat, quadrat, and sp_cover
  table.pcquadrats_present <- aggregate(sp_cover~id+status+dbh+habitat+quadrat+date, t_data, FUN=sum) #sp_cover>0 (summed per quadrat)
  TABLE.pcxquadrat <- rbind(table.pc0quadrats, table.pcquadrats_present) ##combine SP_cover=NA and SP_cover>0 tables
  TABLE.pcxquadrat$dbh <- as.integer(TABLE.pcxquadrat$dbh)
  TABLE.pcxquadrat[is.na(TABLE.pcxquadrat)] = 0 #changes NA from sp_cover to zero
  colnames(TABLE.pcxquadrat)[colnames(TABLE.pcxquadrat)=="sp_cover"] <- "pc" #changes column from sp_cover to pc now that it's a sum by quadrat
  TABLE.pcxquadrat$dbh <- as.integer(TABLE.pcxquadrat$dbh)
  
  #Average Percent Cover by Tree: (ID, status, dbh, and habitat) -- SUM OF SP_COVER PER QUADRAT FOR EACH TREE DIVIDED BY 3
  TABLE.pcxtree <- aggregate(pc ~ id+status+dbh+habitat+date, TABLE.pcxquadrat, FUN=sum) #sums quadrats by tree
  TABLE.pcxtree$pc <- (TABLE.pcxtree$pc)/3 #divides pc by 3 to average quadrats
  colnames(TABLE.pcxtree)[colnames(TABLE.pcxtree)=="pc"] <- "apc" #changes pc to apc (average percent cover) since sum of 3 quadrats/3
  assign("table.apcxtree", TABLE.pcxtree, envir=.GlobalEnv) #assigns PC x Tree to global environment
  return(TABLE.pcxquadrat) }

#cleans data
t_data <- Tables(t_data) 

#richness and cover tables
table.srxquadrat <- Tables.sr(t_data) 
table.pcxquadrat <- Tables.pc(t_data) 

table.srxtree <- table.srxtree %>% mutate(status = as.factor(status),
                                          status = fct_relevel(status, "Alive", "Dying", "Dead"),
                                          status_c = as.numeric(status) - 2) #centered status for ordinal regressions

table.apcxtree <- table.apcxtree %>% mutate(status = as.factor(status),
                                            status = fct_relevel(status, "Alive", "Dying", "Dead"),
                                            status_c = as.numeric(status) - 2,
                                            apc_prop = apc / 100)


#--------------------------------------- FIGURE 2 ------------------------------------------#
########-------------------------------- STEM MAP -----------------------------------########
#-------------------------------------------------------------------------------------------#

#### HANDLING T-DY10 AND T-DY11: have reference, distance, and azimuth from known coordinate 
#Calculate plot x,y from this, and add it into the df later

##### ---- T-DY10
# map ref= 09-0437: x= 166.69 y= 197.52, dist= 4.73, az=0
## coordinates for T-Dy10
refx10 <- 166.69 #reference x coordinate
refy10 <- 197.52 #reference y coordinate
dist10 <- 4.73  #distance from reference to T-Dy10
az10 <- 0 #azimuth from reference to T-Dy10

#calculation: x and y coordinates
x10 <- (sin(az10)+ dist10) + refx10
y10 <- (cos(az10) + dist10) + refy10


#rocky, dying, dbh= 37.9
dbh10 <- 37.9

#make vector with all of this data to add to the coordinates data frame
tdy10 <- c(STEM_TAG = "T-Dy10", DBH= dbh10, PLOT_X= x10, PLOT_Y= y10)


##### ---- T-DY11
# map ref= 09-0437: x= 166.69 y= 197.52,  dist=6.54, az=316
## coordinates for T-Dy11
refx11 <- 166.69 #reference x coordinate
refy11 <- 197.52 #reference y coordinate
dist11 <- 6.54 #distance from reference to T-Dy11
az11 <- 316 #azimuth from reference to T-Dy11

#calculation: x and y coordinates
x11 <- (sin(az11)+ dist11) + refx11
y11 <- (cos(az11) + dist11) + refy11

#rocky, dying, dbh= 24.2
dbh11 <- 24.2

#make vector with all of this data to add to the coordinates data frame
tdy11 <- c(STEM_TAG = "T-Dy11", DBH= dbh11, PLOT_X= x11, PLOT_Y= y11)


#combine vectors
outsidetrees <- as.data.frame(rbind(tdy10, tdy11)) #add this to the data frame stems.samp
outsidetrees$DBH <- as.numeric(outsidetrees$DBH)
outsidetrees$PLOT_X <- as.numeric(outsidetrees$PLOT_X)
outsidetrees$PLOT_Y <- as.numeric(outsidetrees$PLOT_Y)

#sampled trees including 2 outside of the plot
stem_data <- stem_data_total[,c("STEM_TAG","SPECIES", "DBH","PLOT_X", "PLOT_Y")] #ID, dbh, and plot_x, plot_y
stem_data <- stem_data %>% filter(SPECIES=="PIAL") %>% mutate(DBH= na.omit(DBH)) %>%  mutate(DBH = as.numeric(DBH))%>% filter(DBH >= 23) #only sampled 23 cm or larger

stem_data <- full_join(stem_data, outsidetrees)

stems.samp <- subset(stem_data, STEM_TAG %in% table.srxtree$id) #selecting trees that are only in table.srxtree, 84 is correct number sampled
colnames(stems.samp)[colnames(stems.samp)=="STEM_TAG"] <- "id"

only_sampled <- full_join(stems.samp, table.srxtree)

#sampled trees to be plotted
only_sampled <- only_sampled %>% mutate(DBH = case_when(
  dbh >= 23 & dbh <40 ~ "23-40 cm",
  dbh >=40 & dbh <70 ~ "40-70 cm",
  dbh >=70 ~ ">70 cm"),
  DBH = factor(DBH, levels = c("23-40 cm", "40-70 cm", ">70 cm")))  %>% #bins for size
  dplyr::select(-dbh) %>%
  rename(dbh = DBH) %>% mutate(habitat = case_when( habitat == "R" ~ "Rocky",
                                                    habitat == "S" ~ "Soils"))



#### SATELLITE IMAGERY RECTANGLE
square <- read.csv("./Research/Chapter1/FDP1_Paintbrush_Grid_20250814.csv") %>%
  filter(POINT %in% c("A01", "A11", "K01", "K11")) %>% dplyr::select(UTM_X, UTM_Y) #corners of the grid
xmin <- min(square$UTM_X)
xmax <- max(square$UTM_X)
ymin <- min(square$UTM_Y)
ymax <- max(square$UTM_Y)

#rectangle in UTM Zone 12N
rectangle <- st_as_sfc(st_bbox(c(xmin = xmin, ymin = ymin, xmax = xmax, ymax = ymax), crs = st_crs(32612)))

rectangle_sf <- st_sf(geometry = rectangle)

#request imagery
url <- paste0("https://services.arcgisonline.com/ArcGIS/rest/services/", "World_Imagery/MapServer/export")

response <- request(url) |>
  req_url_query(
    bbox = paste(xmin, ymin, xmax, ymax, sep = ","),
    bboxSR = 32612,
    imageSR = 32612,
    size = "800,800",
    format = "jpg",
    f = "json") |>
  req_perform()

resp_body_string(response)

#transform rectangle to Web Mercator
rectangle_3857 <- st_transform(rectangle_sf, 3857)
bb <- st_bbox(rectangle_3857)

#create bounding box
bbox_string <- paste(
  bb["xmin"], bb["ymin"],
  bb["xmax"], bb["ymax"],
  sep = ",")

#request imagery
url <- paste0("https://services.arcgisonline.com/ArcGIS/rest/services/", "World_Imagery/MapServer/export")

response <- request(url) |>
  req_url_query(
    bbox = bbox_string,
    bboxSR = 3857,
    imageSR = 3857,
    size = "800,800",
    format = "jpg",
    f = "image") |>
  req_perform()

#save the image
writeBin(resp_body_raw(response), "FDP1_satellite.jpg")

#display
satellite <- rast("FDP1_satellite.jpg")
ext(satellite) <- ext(
  as.numeric(bb["xmin"]),
  as.numeric(bb["xmax"]),
  as.numeric(bb["ymin"]),
  as.numeric(bb["ymax"]))
crs(satellite) <- "EPSG:3857"

plotRGB(satellite)
plot(st_geometry(rectangle_3857), add = TRUE, border = "black", lwd = 4) 

#save the image
writeBin(resp_body_raw(response), "FDP1_satellite.jpg")

writeRaster(satellite, "satellite.png", overwrite = TRUE)

#read PNG as an RGB array
sat_array <- png::readPNG("satellite.png")
range(sat_array, na.rm = TRUE)
dim(sat_array)

#relative coordinate boundary: (0,0) is SW corner of the plot
xmin_rel <- 0
xmax_rel <- max(square$UTM_X) - min(square$UTM_X)
ymin_rel <- 0
ymax_rel <- max(square$UTM_Y) - min(square$UTM_Y) +10


### translucent satellite imagery
#make RGB more translucent so sampled stem map shows up better
if (length(dim(sat_array)) == 3 && dim(sat_array)[3] == 3) {
  sat_array <- abind::abind(
    sat_array,
    array(1, dim = dim(sat_array)[1:2]),
    along = 3)}

#set transparency to 70%
sat_array[, , 4] <- 0.7

####Plot
ggplot() +
  annotation_raster(raster = sat_array, xmin = xmin_rel, xmax = xmax_rel, ymin = ymin_rel, ymax = ymax_rel) +
  geom_point(data=only_sampled, aes(x=PLOT_X, y=PLOT_Y, fill=fct_relevel(status, "Alive", "Dying", "Dead"), 
                                    shape=habitat, size=dbh), color = "black", stroke =1.3) + 
  scale_shape_manual(values = c(24, 21)) +
  scale_fill_manual(values=c(
    "Alive" = "#5c6951",
    "Dying" = "#a5af90",
    "Dead" = "#a28e77")) +
  scale_x_continuous(breaks = seq(0,200,20), limits = c(0, 200)) + #20 m grid system for 10 columns
  scale_y_continuous(breaks = seq(0,200,20)) + 
  theme_minimal(base_size = 16) + 
  guides(fill = guide_legend(order = 1, override.aes = 
                               list(shape = 21, fill = c("#5c6951", "#a5af90", "#a28e77"), color = "black", size = 4)), 
         shape = guide_legend(order = 2, override.aes = list(size = 4))) +
  labs(x="Plot X (m)", y="Plot Y (m)",shape="Habitat", fill= "Tree Status", size = "DBH") + 
  coord_fixed(ratio=1)
ggsave("./Figure2.jpg", dpi = 300, height= 5.5, width = 6.5)


# SAMPLE SIZES
#status
sa <- nrow(table.srxtree %>% filter(status=="Alive")) #28
sdy <- nrow(table.srxtree %>% filter(status=="Dying")) #32
sd <- nrow(table.srxtree %>% filter(status=="Dead")) #24

#dbh bins
dbhl <- nrow(table.srxtree %>% filter(dbh >=23 & dbh < 40)) #35
dbhm <- nrow(table.srxtree %>% filter(dbh >=40 & dbh < 70)) #33
dbhh <- nrow(table.srxtree %>% filter(dbh >= 70))  #16

#habitat
hr <- nrow(table.srxtree %>% filter(habitat=="R")) #41
hs <- nrow(table.srxtree %>% filter(habitat=="S")) #43


#-------------------------------------- FIGURE 3 ------------------------------------------#
########--------------- BAR CHART: species richness by functional type -------------########
#---------------------- split by habitat, then colored by status --------------------------#

## Creating tables

### Main table: have distinct after species so species richness doesn't have duplicates
# we do want functional type (ft) to have duplicates, so that species richness adds up to correct average per category
t.sr <- t_data %>% dplyr::select(id, status, habitat, sp) %>% distinct() %>%
  mutate(sp = case_when(sp == "ABBI"  ~ "Tree",
                        sp == "PIAL"  ~ "Tree",
                        sp == "POWH2"  ~ "Graminoid",
                        sp == "CARO5"  ~ "Graminoid",
                        sp == "CAPU"  ~ "Graminoid",
                        sp == "POHU"  ~ "Graminoid",
                        sp == "POCU3"  ~ "Graminoid",
                        sp == "POSE"  ~ "Graminoid",
                        sp == "DECE"  ~ "Graminoid",
                        sp == "JUPA"  ~ "Graminoid",
                        sp == "LUSP4"  ~ "Graminoid",
                        sp == "SABR6"  ~ "Forb",
                        sp == "SELA"  ~ "Forb",
                        sp == "ERCO4"  ~ "Forb",
                        sp == "PHPU5"  ~ "Forb",
                        sp == "ANME2"  ~ "Forb",
                        sp == "ARCO9"  ~ "Forb",
                        sp == "BOMI3"  ~ "Forb",
                        sp == "MIOB2"  ~ "Forb",
                        sp == "PEWH"  ~ "Forb",
                        sp == "VASC"  ~ "Shrub",
                        sp == "RILA"  ~ "Shrub",
                        sp == "SEDE2"  ~ "Moss",
                        sp == "RockMoss1"  ~ "Moss",
                        sp == "RockMoss2"  ~ "Moss",
                        sp == "RockMoss3"  ~ "Moss",
                        sp == "Polytrichum"  ~ "Moss")) %>%
  drop_na() %>% rename(ft=sp) %>% 
  mutate(sr_num = 1)

# creating table for error bars: finding mean of the status/habitat combo
error.srbars <- table.srxtree %>% group_by(habitat, status) %>%
  summarise(mean_sr = mean(sr),
            Count = n(),
            std_error = sd(sr)/sqrt(Count)) 

# aggregate ft by each tree, so when you divide by the number of trees per category, it's properly balanced
t.sr <- aggregate(sr_num ~ id + status + habitat + ft, t.sr, FUN=sum) #sr_num is now the species richness number of that functional type


### Tables
# Rocky normalization
num.srr <- t_data %>% dplyr::select(id, status, habitat) %>% filter(habitat== "R") %>% distinct()
n.ra <- length(which(num.srr$status=="Alive")) #14, divide by this # for alive status
n.rdy <- length(which(num.srr$status=="Dying")) #15, divide by this # for dying status
n.rd <- length(which(num.srr$status=="Dead")) #12, divide by this # for dead status


t.srr <- t.sr %>% filter(habitat == "R") %>%
  mutate(ft_prop = case_when(status == "Alive" ~ sr_num/n.ra,
                             status == "Dying" ~ sr_num/n.rdy,
                             status == "Dead" ~ sr_num/n.rd)) %>%
  group_by(status) %>%
  mutate(total_sr = sum(ft_prop)) %>% ungroup()

# Soils normalization
num.srs <- t_data %>% dplyr::select(id, status, habitat) %>% filter(habitat== "S") %>% distinct()
n.sa <- length(which(num.srs$status=="Alive")) #14, divide by this # for alive status
n.sdy <- length(which(num.srs$status=="Dying")) #17, divide by this # for dying status
n.sd <- length(which(num.srs$status=="Dead")) #12, divide by this # for dead status

t.srs <- t.sr %>% filter(habitat == "S") %>% 
  mutate(ft_prop = case_when(status == "Alive" ~ sr_num/n.sa,
                             status == "Dying" ~ sr_num/n.sdy,
                             status == "Dead" ~ sr_num/n.sd)) %>%
  group_by(status) %>%
  mutate(total_sr = sum(ft_prop)) %>% ungroup()


## Plots

# Rocky figure
plot.srr <- ggplot() +
   geom_col(data=t.srr, position="stack", aes(x=fct_relevel(status, "Alive", "Dying", "Dead"), y=ft_prop, fill=ft)) +
  geom_col(data=t.srr, aes(x= fct_relevel(status, "Alive", "Dying", "Dead"), y = total_sr), 
           fill = NA, color = "black", linewidth=.5 , position = position_identity()) + 
  
   geom_errorbar(data= (error.srbars %>% filter(habitat =="R")),
              aes(x=fct_relevel(status, "Alive", "Dying", "Dead"),
                  y= mean_sr, ymin=mean_sr - std_error, ymax= mean_sr + std_error), width=.15, inherit.aes=FALSE) +
  labs(x="Tree Status", y="Species Richness", fill="Functional Type", title= "Rocky") +
  scale_fill_manual(values= c( "#A8D0CFFF", "#F0EEE5FF" , "#48594EFF","#5B6C88FF", "#BABBB1FF")) +
  coord_cartesian(ylim=c(0,4.5)) + theme_minimal(base_size = 16) +
  theme(plot.title = element_text(face = "bold")) 

# Soils figure
plot.srs <- ggplot() + 
  geom_col(data=t.srs, position="stack", aes(x=fct_relevel(status, "Alive", "Dying", "Dead"), y=ft_prop, fill=ft)) + 
  geom_col(data=t.srs, aes(x= fct_relevel(status, "Alive", "Dying", "Dead"), y = total_sr), 
           fill = NA, color = "black", linewidth=.5 , position = position_identity()) + 
  
   geom_errorbar(data= (error.srbars %>% filter(habitat =="S")), 
                 aes(x=fct_relevel(status, "Alive", "Dying", "Dead"), 
                     y= mean_sr, ymin=mean_sr - std_error, ymax= mean_sr + std_error), width=.15, inherit.aes=FALSE) +
  labs(x="Tree Status", y="Species Richness", fill="Functional Type", title= "Soils") +
  scale_fill_manual(values= c( "#A8D0CFFF", "#F0EEE5FF" , "#48594EFF","#5B6C88FF", "#BABBB1FF")) +
  coord_cartesian(ylim=c(0,4.5))  + theme_minimal(base_size = 16) +
  theme(plot.title = element_text(face = "bold")) 


#-------------------------------- FIGURE 3 cont. -----------------------------------------#
########-------------- BAR CHART: percent cover by functional type ----------------########
#---------------------- split by habitat, then colored by status -------------------------#
t.pc <- t_data %>% dplyr::select(id, status, dbh, habitat, sp, sp_cover) %>%
  mutate(sp = case_when(sp == "ABBI"  ~ "Tree",
                        sp == "PIAL"  ~ "Tree",
                        sp == "POWH2"  ~ "Graminoid",
                        sp == "CARO5"  ~ "Graminoid",
                        sp == "CAPU"  ~ "Graminoid",
                        sp == "POHU"  ~ "Graminoid",
                        sp == "POCU3"  ~ "Graminoid",
                        sp == "POSE"  ~ "Graminoid",
                        sp == "DECE"  ~ "Graminoid",
                        sp == "JUPA"  ~ "Graminoid",
                        sp == "LUSP4"  ~ "Graminoid",
                        sp == "SABR6"  ~ "Forb",
                        sp == "SELA"  ~ "Forb",
                        sp == "ERCO4"  ~ "Forb",
                        sp == "PHPU5"  ~ "Forb",
                        sp == "ANME2"  ~ "Forb",
                        sp == "ARCO9"  ~ "Forb",
                        sp == "BOMI3"  ~ "Forb",
                        sp == "MIOB2"  ~ "Forb",
                        sp == "PEWH"  ~ "Forb",
                        sp == "VASC"  ~ "Shrub",
                        sp == "RILA"  ~ "Shrub",
                        sp == "SEDE2"  ~ "Moss",
                        sp == "RockMoss1"  ~ "Moss",
                        sp == "RockMoss2"  ~ "Moss",
                        sp == "RockMoss3"  ~ "Moss",
                        sp == "Polytrichum"  ~ "Moss")) %>% 
  rename(ft=sp) %>% mutate(sp_cover = replace_na(sp_cover, 0)) %>%
  group_by(id, ft) %>% mutate(ft_cover = sum(sp_cover)) %>% 
  group_by(id, status, habitat, ft) %>% distinct() %>% dplyr::select(-sp_cover) %>%
  distinct() %>% group_by(id) %>% mutate(total_cov = sum(ft_cover)) %>% drop_na()


### Tables 
# Rocky normalization

t.pcr <- t.pc %>% filter(habitat == "R") %>% 
  mutate(ft_cover = case_when(status == "Alive" ~ ft_cover/(n.ra*3), #divide by number of live rocky trees and by 3 since we want out of 100%, not 300%
                             status == "Dying" ~ ft_cover/(n.rdy*3),
                             status == "Dead" ~ ft_cover/(n.rd*3))) %>%
  group_by(status) %>%
  mutate(total_pc = sum(ft_cover)) %>% ungroup()
  
# Soils normalization
t.pcs <- t.pc %>% filter(habitat == "S") %>% 
  mutate(ft_cover = case_when(status == "Alive" ~ ft_cover/(n.sa*3), #divide by this # multiplied by 3 for alive status since there are 3 quadrats and we want out of 100%, not 300%
                             status == "Dying" ~ ft_cover/(n.sdy*3),
                             status == "Dead" ~ ft_cover/(n.sd*3))) %>%
  group_by(status) %>%
  mutate(total_pc = sum(ft_cover)) %>% ungroup()



#### error bars calculated using table.apcxtree
error.pcbars <- table.apcxtree %>% group_by(habitat, status) %>%
  summarise(mean_pc = mean(apc),
            sd_pc = sd(apc),
            Count = n(),
            std_error = sd_pc/sqrt(Count))


## Plots

# Rocky figure
plot.pcr <- ggplot() + 
  geom_col(data=t.pcr, position="stack", aes(x=fct_relevel(status, "Alive", "Dying", "Dead"), y=ft_cover, fill=ft)) + 
  geom_col(data=t.pcr, aes(x= fct_relevel(status, "Alive", "Dying", "Dead"), y = total_pc), # gives black outline for total pc
           fill = NA, color = "black", linewidth=.5 , position = position_identity()) + 
   geom_errorbar(data= (error.pcbars %>% filter(habitat == "R")), 
                 aes(x=status, 
                    y= mean_pc, ymin= mean_pc - std_error, ymax= mean_pc + std_error), width=.15, inherit.aes=FALSE) +
  labs(x="Tree Status", y="Average Percent Cover", fill="Functional Type") +
  scale_fill_manual(values= c( "#A8D0CFFF", "#F0EEE5FF" , "#48594EFF","#5B6C88FF", "#BABBB1FF")) +
  coord_cartesian(ylim=c(0,45))  + theme_minimal(base_size = 16) +
  theme(plot.title = element_text(face = "bold")) 

# Soils figure
plot.pcs <- ggplot() + 
  geom_col(data=t.pcs, position="stack", aes(x=fct_relevel(status, "Alive", "Dying", "Dead"), y=ft_cover, fill=ft)) + 
  geom_col(data=t.pcs, aes(x= fct_relevel(status, "Alive", "Dying", "Dead"), y = total_pc), 
           fill = NA, color = "black", linewidth=.5 , position = position_identity()) + 
  geom_errorbar(data= (error.pcbars %>% filter(habitat == "S")), 
                aes(x=status, 
                     y= mean_pc, ymin=mean_pc - std_error, ymax= mean_pc + std_error), width=.15, inherit.aes=FALSE) +
  labs(x="Tree Status", y="Average Percent Cover", fill="Functional Type") +
  scale_fill_manual(values= c( "#A8D0CFFF", "#F0EEE5FF" , "#48594EFF","#5B6C88FF", "#BABBB1FF")) +
  coord_cartesian(ylim=c(0,45)) + theme_minimal(base_size = 16) +
  theme(plot.title = element_text(face = "bold")) 

# Combine all plots
plot.srr + plot.srs + plot.pcr + plot.pcs + plot_layout(guides= "collect", axes="collect") #patchwork package for collecting legends/axes
ggsave("./Figure3.jpg", height=6.5, width=8.5, dpi=300)


#------------------------------------------------------------------------------------------#
#####--------------------------------- REGRESSIONS ------------------------------------#####
#------------------------------------------------------------------------------------------#

var(table.srxtree$sr) #2.51
mean(table.srxtree$sr) #2.98
#since var ~= mean and count data: sr --> Poisson

#### STATUS PREDICTING RICHNESS & COVER
glm.sr <- glm(sr ~ status_c*habitat, family = "poisson", data = table.srxtree)
summary(glm.sr) # status: p = .973, habitat: p = 1.27e-5, interaction: p = .874
glm.sr$deviance / glm.sr$df.residual
confint(glm.sr) #profile likelihood CI

br.pc <- betareg(apc_prop ~ status_c*habitat, data = table.apcxtree) #use apc_prop (proportion) since bounded between (0,1) and continuous --> beta regression
summary(br.pc) # status: p = .5396, habitat: p = .002, interaction: p = .387
br.pc$pseudo.r.squared
br.pc$n
br.pc$df.null
confint(br.pc)

#### STATUS PREDICTING SHANNON DIVERSITY INDEX
# status and habitat interaction term
df.sdi <- t_data[,c("id","status", "dbh", "habitat", "quadrat", "sp", "sp_cover")] 
df.sdi <- na.omit(df.sdi)
df.sdi <- df.sdi %>% group_by(id) %>% 
  mutate(SDI = diversity(sp_cover, index = "shannon")) %>%
  dplyr::select(status, habitat, SDI) %>% distinct() %>%
  mutate(status = as.factor(status),
         status = fct_relevel(status, "Alive", "Dying", "Dead"),
         status_c = as.numeric(status) - 2)
hist(df.sdi$SDI) #relatively Gaussian
lm.div <- lm(SDI ~ status_c*habitat, data = df.sdi)
summary(lm.div)
confint(lm.div)
#plot(lm.div)
shapiro.test(lm.div$residuals) # p = .13, residuals Gaussian

###### UNIVARIATE MODELS
## DBH
df.sdi <- t_data[,c("id","status", "dbh", "habitat", "quadrat", "sp", "sp_cover")] 
df.sdi <- na.omit(df.sdi)
df.sdi <- df.sdi %>% group_by(id) %>% 
  mutate(SDI = diversity(sp_cover, index = "shannon")) %>%
  dplyr::select(dbh, SDI) %>% distinct()
lm.dbh <- lm(SDI ~ dbh, data = df.sdi)
summary(lm.dbh)
confint(lm.dbh)
#plot(lm.dbh)
shapiro.test(lm.dbh$residuals) # p = .06 so we fail to reject the null hypothesis that the residuals are Gaussian

## Quadrat
df.sdi <- t_data[,c("id","quadrat", "sp", "sp_cover")] 
df.sdi <- na.omit(df.sdi)
df.sdi <- df.sdi %>% group_by(id, quadrat) %>% 
  mutate(SDI = diversity(sp_cover, index = "shannon")) %>%
  dplyr::select(id, quadrat, SDI) %>% distinct()
lm.quadrat <- lm(SDI ~ quadrat, data = df.sdi)
summary(lm.quadrat)
confint(lm.quadrat)
#plot(lm.quadrat)
shapiro.test(lm.quadrat$residuals) # p = .7.79e-14 so we reject the null hypothesis that the residuals are Gaussian


#-------------------------------------- FIGURE 4 -----------------------------------------#
####----- NMDS: rocky and soils species compositions compared to unforested areas -----####
#---------------------- create habitat/status combo to color by --------------------------#

###### PRESENCE/ABSENCE: JACCARD INDEX 

sp <- c("ANME2", "SIPR", "PHEM", "HYSC5", "CHAN9", "LEPY2", "CLLA2", "PEGR2", "KAMI", "BIBI5","BOLY",
        "EUEN", "PERA", "MILE2", "VEWO2", "EPCL", "SOMU", "ERGL5", "ERLE6", "POGL18", "RAES",
        "LUHI4", "ELEL5", "JUME3", "CASP5", "CAMI7", "JUPA", "JUDR", "RUID", "JUCO6", "POHU") #unforested area species
id <- rep("no_tree", length(sp))
status <- rep("Unforested", length(sp))
dbh <- rep(0, length(sp))
habitat <- rep("meadow", length(sp))
sort(sp)
no_trees <- cbind(id, status, dbh, habitat, sp)

#format tree data into wide format
tree_quadrats <- t_data[,c("id","status", "dbh", "habitat", "sp")]


plot <- rbind(no_trees, tree_quadrats) #combine unforested inventory and quadrat rows

#change sp=NA presence to 0, if sp not NA then presence=1
plot$presence <- ifelse(is.na(plot$sp), 0, 1)

#ignoring quadrat, so take unique values
plot <- unique(plot)

#change to wide format
df <- plot %>% pivot_wider(names_from= sp, values_from = presence, values_fill = 0) %>% unite(location, status, habitat, sep=".") %>%
  mutate(location = case_when(location == "Alive.R" ~ "Alive, Rocky",
                              location == "Alive.S" ~ "Alive, Soils",
                              location == "Dying.R" ~ "Dying, Rocky",
                              location == "Dying.S" ~ "Dying, Soils",
                              location == "Dead.R" ~ "Dead, Rocky",
                              location == "Dead.S" ~ "Dead, Soils",
                              location == "Unforested.meadow" ~ "Unforested")) %>% dplyr::select(-dbh)


#create NMDS
set.seed(1)
nmds.pa <- metaMDS(comm=df[,3:ncol(df)], k=3, distance='jaccard', try=100, binary=TRUE)
ds.pa <- as.data.frame(scores(nmds.pa, "sites")) 
ds.pa <- cbind(ds.pa, df[,c("location")])
ss.pa <- as.data.frame(scores(nmds.pa, "species"))
ss.pa$species <- rownames(ss.pa)
ss.pa <- ss.pa[rownames(ss.pa) != "NA", ]


##GGORDIPLOT
nmds.p <- gg_ordiplot(nmds.pa, groups=ds.pa$location, kind="sd", 
                       ellipse=TRUE, spiders=F, pt.size=3) #save plot and then extract plot for use with ggplot for better handling
points <- nmds.p$df_ord #ordination points extracted from gg_ordiplot

colors.nmds <- c("#693829FF","#A67538FF", "#CFB267FF","#117733FF","#96B478FF" , "grey", "blue")


#FIGURE
set.seed(1)
ggplot(points, aes(x = x, y = y)) + 
  geom_jitter(aes(color = Group),size= 2.5, width = 0.05, height = 0.05) + #jitter extracted points
  # geom_polygon(data = nmds.p$df_ellipse, aes(x = x, y = y, color=Group), fill=NA) + #add in ellipses
  stat_ellipse(aes(x=x,y=y,color=Group),linewidth = .7, level = 0.95, na.rm = TRUE) + # can't draw ellipse for unforested point, since only 1
  labs(color="Location", x="NMDS1", y="NMDS2") + 
  geom_text_repel(data=ss.pa, aes(x=NMDS1, y=NMDS2,, label=species), box.padding =.3, max.overlaps= 85, show.legend=F)+ #jitters text and draws line to point
  annotate(geom="label", x=1.75, y=-2.45, size=4, label=paste("Stress: ", round(nmds.pa$stress, digits=3))) +
  scale_color_manual(values=colors.nmds, breaks=c('Alive, Rocky', 'Dying, Rocky', 'Dead, Rocky', 'Alive, Soils', 'Dying, Soils', 'Dead, Soils', 'Unforested')) + #breaks reorders legend 
  theme(text = element_text(size = 18) ) + theme_minimal(base_size = 14)
ggsave("./Figure4.jpg", height=8.25, width=10.8, dpi=300)



#------------------------------------------TABLE 1------------------------------------------#
####------------------------------ AND SUPPLEMENTARY MATERIALS --------------------------####
#-------------------------------------------------------------------------------------------#

## TABLE S1
t.sh <- t_data[,c("id","status", "dbh", "habitat", "sp", "sp_cover")] %>% # table for sp cover by status/habitat combo
  mutate(Status_Habitat = str_c(status, habitat, sep = "_")) %>% 
  group_by(Status_Habitat, sp) %>%
  summarise(Cover = sum(sp_cover), .groups = "drop") %>%
  pivot_wider(names_from = Status_Habitat, values_from = Cover) %>%
  filter(sp != "NA")
tableS1 <- t.sh %>% mutate(net_R = as.numeric(Dead_R - Alive_R), net_S = Dead_S - Alive_S) %>%
  dplyr::select(sp, Alive_R, Dead_R, net_R, Alive_S, Dead_S, net_S)
tableS1 <- tableS1[rowSums(is.na(tableS1)) < (ncol(tableS1) - 1), ] %>% arrange(sp) #get rid of rows with all NAs
tableS1[is.na(tableS1)] <- 0 #set NAs to 0

#summary stats: put at bottom of table 
colSums(tableS1[,c(2,3,5,6)])
698 - 648 # 50% cumulative cover increase for rocky
1082 - 1573 # -491 cumulative cover change for soils

tableS1 %>% filter(Alive_R != 0, Dead_R == 0) %>% nrow() #species lost R = 7
tableS1 %>% filter(Alive_R == 0, Dead_R != 0) %>% nrow() #species gained R = 5

tableS1 %>% filter(Alive_S != 0, Dead_S == 0) %>% nrow() #species lost S = 5
tableS1 %>% filter(Alive_S == 0, Dead_S != 0) %>% nrow() #species gained S = 1

#table output
write.csv(tableS1, "TableS1.csv")


## TABLE 1
table1 <- t.sh %>% mutate(Alive_RA = round(Alive_R/(n.ra*3), 2), #dividing by sample sizes and 3 quadrats to get avg cover
                          Dying_RA = round(Dying_R/(n.rdy*3), 2), #round to 2 decimal places
                          Dead_RA = round(Dead_R/(n.rd*3), 2),
                          Alive_SA = round(Alive_S/(n.sa*3), 2),
                          Dying_SA = round(Dying_S/(n.sdy*3), 2),
                          Dead_SA = round(Dead_S/(n.sd*3), 2)) %>%
  dplyr::select(sp, Alive_RA, Dying_RA, Dead_RA, Alive_SA, Dying_SA, Dead_SA)

#table output
write.csv(table1, "Table1.csv")
#I added unforested species from the "sp" vector and sorted alphabetically by functional type in Word for the final table.
#I also created the mortality effect column in Word.

## TABLE S2
#scientific names in italics, codes not
#output can be blurry when using kableExtra and it outputs an image, so just wrote it to a csv

#28 forbs
col1 <- c(paste0("ANME2- <i> Antennaria media* </i> "),
          paste0("ARCO9- <i> Arnica cordifolia* </i>"),
          paste0("BOST4- <i> Boechera microphylla* </i>"),
          paste0("ERCO4- <i> Erigeron compositus* </i> "),
          paste0("MIOB2- <i> Minuartia obtusiloba* </i>"),
          paste0("PEWH- <i> Penstemon whippleanus* </i>"),        
          paste0("PHPU5- <i> Phlox pulvinata* </i> "),
          paste0("SABR6- <i> Saxifraga bronchialis* </i> "),
          paste0("SELA- <i> Sedum lanceolatum* </i>"),
          paste0("BIBI5- <i> Bistorta bistortoides </i>"),
          paste0("BOLY- <i>Boechera lyallii</i>"),
          paste0("CHAN9- <i> Chamerion angustifolium </i>"),
          paste0("CLLA2- <i> Claytonia lanceolata </i>"),
          paste0("EPCL- <i>Epilobium clavatum </i>"),
          paste0("ERGL5- <i>Erigeron glacialis </i>"),
          paste0("ERLE6- <i>Erigeron leiomerus </i>"),
          paste0("EUEN- <i> Eucephalus engelmannii </i>"),
          paste0("HYSC5- <i> Hypericum scouleri </i>"),
          paste0("KAMI- <i> Kalmia microphylla </i>"),
          paste0("LEPY2- <i> Lewisia pygmaea </i>"),
          paste0("MILE2- <i>Mimulus lewisii </i>"),
          paste0("PEGR2- <i> Pedicularis groenlandica </i>"),
          paste0("PERA- <i> Pedicularis racemosa </i>"),
          paste0("POGL18- <i>Potentilla glaucophylla </i>"),
          paste0("RAES- <i>Ranunculus eschscholtzii </i>"),
          paste0("SIPR- <i> Sibbaldia procumbens </i>"),
          paste0("SOMU-<i> Solidago multiradiata </i>"),
          paste0("VEWO2- <i> Veronica wormskjoldii </i>"))

#16 graminoids
col2 <- c(paste0("CARO5- <i> Carex rossii* </i>"),
          paste0("JUPA- <i>Juncus parryi* </i>"),
          paste0("LUSP4- <i>Luzula spicata* </i>"),
          paste0("CAPU- <i> Calamagrostis purpurascens* </i>"),
          paste0( "DECE- <i>Deschampsia cespitosa* </i>"),         
          paste0("POCU3- <i>Poa cusickii* </i>"),
          paste0("POSE- <i>Poa secunda* </i>"),
          paste0("POWH2- <i>Poa wheeleri* </i>"),
          paste0("POHU- <i>Podagrostis humilis* </i>"),
          paste0("CAMI7- <i>Carex microptera </i>"),
          paste0("CASP5- <i>Carex spectabilis </i>"),
          paste0("JUDR- <i>Juncus drummondii </i>"),
          paste0("JUME3- <i>Juncus mertensianus </i>"),
          paste0("LUHI4- <i>Luzula hitchcockii </i>"), 
          paste0("ELEL5- <i>Elymus elymoides </i>"),
          
          "", "", "" ,"", "", "", "", "", "", "", "", "", "") #adding empty cells so same length as forb vector  

col3 <- c(paste0("RILA- <i> Ribes lacustre* </i>"),
          paste0("VASC-<i> Vaccinium scoparium* </i>"), 
          paste0("JUCO6- <i>Juniperus communis </i>"), 
          paste0("PHEM- <i>Phyllodoce empetriformis </i>"), 
          paste0("RUID- <i>Rubus idaeus </i>"), 
          
          "" , "", "", "", "" , "", "", "", "" , "", "",
          "", "", "" , "", "", "", "" , "", "", "", "" , "")

col4 <- c(paste0("ABBI- <i>Abies bifolia* </i>"),
          paste0("PIAL-<i> Pinus albicaulis* </i>"),
          paste0("PIEN- <i>Picea engelmannii </i>"), 
          "", "", "", "", "","", "", "" , "","", "", "" , "", "",
          "", "" , "", "", "", "" , "", "", "", "" , "")

col5 <- c(paste0(" <i> Polytrichum </i> spp.*"), 
          paste0("SEDE2- <i>Selaginella densa* </i>"), 
          "RockMoss1*", 
          "RockMoss2*", 
          "RockMoss3*", 
          "", "", "", "", "", "" , "","", "", "" , "","",
          "", "" , "", "", "", "" , "", "", "", "" , "")

sp.table <- cbind(col1, col2)
sp.table <- cbind(sp.table, col3)
sp.table <- cbind(sp.table, col4)
sp.table <- cbind(sp.table, col5)
colnames(sp.table) <- c("Forb", "Graminoid", "Shrub", "Tree", "Moss")
str(sp.table)

## writing sp.table to csv
sp.table <- as.data.frame(sp.table) 
sp.table <- sp.table %>%
  mutate(across(where(is.character), ~ gsub("<i>|</i>", "", .))) %>%
  mutate(across(where(is.character), ~ sub("/", "", .)))

write.csv(sp.table, "TableS2.csv")

## TABLE S3
#### table for group centroids
c <- nmds.p$df_mean.ord
dmat <- as.matrix(dist(c[,2:3], method="euclidean"))
rownames(dmat) <- c$Group
colnames(dmat) <- c$Group
xy <- t(combn(colnames(dmat), 2))
distances <- data.frame(xy, Distance= round( dmat[xy], 2))
distances <- 
  distances %>% arrange(Distance) %>% rename("Location 1" = X1, "Location 2" = X2)  # %>% kbl() %>%  kable_classic(full_width = F, html_font = "Times New Roman")

write.csv(distances, "TableS3.csv") 

## FIGURES S1-S3
#### PERMANOVA + BETADISPER FOR GROUP CENTROIDS
d_num <- df %>% dplyr::select(where(is.numeric)) #df is from line 640 (Figure 4 NMDS), only want numerical values
df <- df[order(rownames(df)),]
d_num <- d_num[order(rownames(d_num)),]
all(rownames(df) == rownames(d_num))
dist_obj <- vegdist(d_num, method="jaccard", binary=TRUE)

set.seed(1)
adonis2(dist_obj ~ location, 
        data = df,
        permutations = 9999) # p = .001

set.seed(1)
bd <- betadisper(dist_obj, df$location)
anova(bd) # dispersion within groups are significantly different between groups.
#Therefore, PERMANOVA significance might not reflect group centroid differences: 
#see which groups have similar dispersion AND different group centroids

set.seed(1)
permutest(bd, pairwise = TRUE, permutations = 9999)
#Therefore, comparisons can be made between (since p > .05, dispersions are similar)
# alive rocky - dying rocky, 
# alive soils - dying soils, alive soils - dead soils, dying soils - dead soils
# alive soils - dead rocky, dying soils - dead rocky, dead rocky - dead soils 


set.seed(1)
pairwise.adonis(dist_obj, df$location, sim.method = "jaccard", p.adjust.m =  "bonferroni", perm = 9999)
# df for dyr (15) and dys (17) = 15+17-2= 30 -->  F1,30


## FIGURE S4
glm.q <- glm(sr ~ quadrat, family = "poisson", data = table.srxquadrat)
summary(glm.q) # 120 significantly differs from 0 (intercept) and 240
