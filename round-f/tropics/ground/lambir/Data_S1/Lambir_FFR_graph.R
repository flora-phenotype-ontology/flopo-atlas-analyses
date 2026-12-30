# --------------------------------------------------------- #
#              R script for Lambir_FFR dataset              #
#             at DOI: 10.5281/zenodo.13892251               #
#                                                           #
#          Last modified by S. Sakai 2024.12.06             #
# --------------------------------------------------------- #

library(tidyr) # packageVersion("tidyr") ‘1.3.1’
library(ggplot2) # packageVersion("ggplot2") ‘3.5.0’
library(dplyr) # packageVersion("dplyr") ‘1.1.4’

# check version
# R.Version() #  "R version 4.3.3 (2024-02-29 ucrt)"

# load data

phenology.dt <- read.csv("Lambir_FFR/Lambir_FFR_phenology.csv")
plant_list.dt <- read.csv("Lambir_FFR/Lambir_FFR_plantlist.csv")
cnc_list.dt <- read.csv(file = "Lambir_FFR/Lambir_FFR_cnclist.csv")
species <- read.csv(file = "Lambir_FFR/Lambir_FFR_species.csv")


# ------------------------------- #
#  check contents of the dataset  #
# ------------------------------- #

dim(species)
dim(plant_list.dt)
dim(phenology.dt)
dim(cnc_list.dt)

# number of individuals # 619
length(unique(phenology.dt$idno)) # no of individuals in phenology.dt
id_list.dt <- distinct(plant_list.dt[,c("spc","idno","loc","size")])
length(id_list.dt$idno) # no of individuals in plant_list.dt

# number of species # 305
length(unique(plant_list.dt$spc)) # no of species in plant_list.dt

# maximum number of individuals per species # 21
id_list.dt$spc %>% table() %>% data.frame() %>% filter(Freq == max(Freq)) 

# proportion of species with multiple individuals # 0.3508197
id_list.dt$spc %>% table() %>% data.frame() %>% 
  filter(Freq > 1) %>% nrow() / length(unique(id_list.dt$spc))

# the number of individuals with reproductive records # 536
length(unique(phenology.dt$idno[phenology.dt$ar != "G0"]))

# the number of individuals per site #  CBP, 450; Crane, 118; ORT, 51 
table(id_list.dt$loc)

# the number of species of each lfm # E(24), G(7), L(39), T2(13), T3(75), T4(86), T5(47)
table(species$lfm)

# data check
table(is.element(phenology.dt$obno,plant_list.dt$obno))
table(is.element(plant_list.dt$obno,phenology.dt$obno))

table(is.element(plant_list.dt$spc,species$spc))
table(is.element(plant_list.dt$spc,species$spc))


# ------------------------ #
#           FIG 2          #
# ------------------------ #

# organize data
desired_labels <- as.character(seq(1994,2011,by = 2))
desired_categories <- c(); j <- 1
cnc_list.dt.lg <- cnc_list.dt[,c("cnc","CBP","Crane","ORT")] %>% 
  pivot_longer(cols = CBP:ORT,names_to = "loc",values_to = "no")
cnc_list.dt.lg$loc <- factor(cnc_list.dt.lg$loc,levels = c("Crane","ORT","CBP"))
for (i in desired_labels){
  desired_categories[j] <- as.character(cnc_list.dt$cnc[which(substr(cnc_list.dt$cnc,2,5) == i)[1]])
  j <- j + 1
}

# draw a graph
cnc_list.dt.lg <- cnc_list.dt[,c("cnc","min_d","CBP","Crane","ORT")] %>% 
  pivot_longer(cols = CBP:ORT,names_to = "loc",values_to = "no")
cnc_list.dt.lg$loc <- factor(cnc_list.dt.lg$loc,levels = c("CBP","ORT","Crane"))

g2 <- ggplot(cnc_list.dt.lg, aes(x=as.Date(min_d), y=no)) +
  geom_linerange(aes(x=as.Date(min_d), ymax=no, ymin=0,color = loc)) +
  scale_color_manual(values = c("#009E73","#D55E00","#0072B2"),
                     labels = c("Canopy Biology Plot (CBP)", "Operation Raleigh Tower (ORT)", "Crane Plot (Crane)")) + 
  facet_wrap(~loc,nrow = 3, scales = "free_y") + 
  theme_bw() + theme(legend.position = "top", legend.justification = "left") + 
  labs(col = "Site    ", x = "Censuses", y = "No. of observed plants") +
  theme(strip.text = element_blank())
g2


# ------------------------ #
#           FIG 3          #
# ------------------------ #

# organize data
obsno.dt <- phenology.dt[,c("cnc","idno","loc")] %>% distinct()
obsno.tab.dt <- table(obsno.dt$idno) %>% data.frame()
colnames(obsno.tab.dt) <- c("idno","no")
obsno.tab.dt <- merge(obsno.tab.dt,id_list.dt[,c("idno","loc")])
obsno.tab.dt$loc <- factor(obsno.tab.dt$loc,levels = c("CBP","ORT","Crane"))

site_names <- c(
  `CBP` = "Canopy Biology Plot (CBP)",
  `ORT` = "Operation Raleigh Tower (ORT)",
  `Crane` = "Crane Plot (Crane)"
)

# draw a graph
g3 <- ggplot(obsno.tab.dt,aes(x = no)) + geom_histogram(binwidth = 25) +
  facet_wrap(~loc, labeller = as_labeller(site_names)) + theme_bw() +
  labs(x = "No. of censuses observed", y = "No. of plants")
g3


# ------------------------ #
#           FIG 6          #
# ------------------------ #

# identify flowering and fruiting records
flw_list0 <- c("P+","P1","P2","P3","P4")
phenology.dt$flw_0 <- ifelse((phenology.dt$flw=="" | 
                      is.na(charmatch(phenology.dt$flw,flw_list0)) |
                      !is.element(phenology.dt$ar,c("G1","G2","G3"))),0,1)
phenology.dt$frt_0 <- ifelse((phenology.dt$frm=="" |
                      is.na(charmatch(phenology.dt$frm,flw_list0)) |
                      !is.element(phenology.dt$ar,c("G1","G2","G3"))),0,1)

# unite records of the same individuals in a census
flw.dt <- aggregate(flw_0 ~ cnc + idno, data = phenology.dt, max)
frt.dt <- aggregate(frt_0 ~ cnc + idno, data = phenology.dt, max)

# combine flowering and fruiting data
d1 <- data.frame(cbind(table(flw.dt$cnc),table(flw.dt$cnc,flw.dt$flw_0),
                       table(frt.dt$cnc,frt.dt$frt_0)))
colnames(d1) <- c("totaln","flw_0_0","flw_0_1","frt_0_0","frt_0_1")

# calculate proportions
d1$flwprop <- d1$flw_0_1/d1$totaln
d1$frtprop <- d1$frt_0_1/d1$totaln

# add dates
d2 <- data.frame(rownames(d1),d1[,c("flwprop","frtprop")])
colnames(d2) <- c("cnc","flwprop","frtprop")
d3 <- merge(d2,cnc_list.dt[,c("cnc","min_d")],by="cnc")
d3.long <- pivot_longer(d3, cols=2:3, names_to = "phen", values_to = "prop")

# draw a graph
g1 <- ggplot() +
  geom_line(data = d3.long, aes(y = prop,x = as.Date(min_d), col = phen), linewidth = 0.5) +
  scale_color_manual(values = c("blue4","tan1"), labels = c("Flowering", "Fruiting")) +
 # scale_color_manual(values = c("blue4","tan1")) +
  labs (y = "Proportion", x = "Years", col = "Reproductive status     ") +
  theme_bw()  + theme(legend.position  = "top") 
g1

