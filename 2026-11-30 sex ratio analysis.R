### differences in sex ratios ###

# call in data sets 
cap <- read.csv("capture-events.csv")
day <- read.csv("session-days.csv")
ind <- read.csv("capture-individuals.csv")
site.dat <- read.csv("site-metadata.csv")

# actually only need ind dataset woo

# want only pele data so subsetting ind dataset 
ind.pele <- ind[which(ind$species=="PELE"),]

## data cleaning ##
# need to remove individuals that are missing sex
ind.pele <- ind.pele[!is.na(ind.pele$sex),]

# remove issues tags where there was discrepancies
# in sex or species
ind.pele <- ind.pele[!ind.pele$tag %in% c(1069, 1082, 1415),]

# remove any individuals which are missing site
ind.pele <- ind.pele[!is.na(ind.pele$site),]

# check if any NAs present
length(which(is.na(ind.pele$tag)))
length(which(is.na(ind.pele$sex)))
length(which(is.na(ind.pele$site)))

## calculating sex ratios ##

# creating column where is male =false and if female =true
# this is to make totaling easier
ind.pele$is.female <- ifelse(ind.pele$sex=="f", TRUE, FALSE)

# sum number of females and number of total individuals per site
site.ratios <- aggregate(is.female~site, ind.pele, sum)
site.ratios$ total.ind <- aggregate(tag~site,
                                    ind.pele, length)$tag

# calculate actual ratios
site.ratios$ratio <- 
  site.ratios$is.female / site.ratios$total.ind

# add whether suburban or rural site
site.ratios$urban.level <- site.dat$type[match(site.ratios$site,
                                               site.dat$site)]
## analyzing differences ##

# concerned about small sample sizes
# should i do them by primary session?
# with ratio proportions should I do a weighted 
# binomial GLM
# contingency table and fishers exact test / chi squared?

