### differences in sex ratios ###

# call in data sets 
cap <- read.csv("capture-events.csv")
day <- read.csv("session-days.csv")
ind <- read.csv("capture-individuals.csv")
site.dat <- read.csv("site-metadata.csv")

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

# want to add sex column to cap
cap$sex <- ind.pele$sex[match(cap$tag, ind.pele$tag)]

# remove individuals missing sex
cap <- cap[!is.na(cap$sex),]

# add site column to match dates when at those sites
cap$site <- ind.pele$site[match(cap$tag, ind.pele$tag)]

# added empty column to "cap" data frame
cap$primary <- NA

# adds columns to data set "day": now have columns to denote when each primary session began ("first")
# and ended ("last") as well as the days 1-4 (secondary sessions) within each primary session
# "as.Date" converts dates in csv file to be identified as dates in R
day$day1 <- as.Date(day$first)
day$day2 <- day$day1+1
day$day3 <- day$day2+1
day$day4 <- day$day3+1

# remove entry for tag 1033 because it was recorded as different site (noon) than its actual
# site location (field)
cap <- cap[-which(cap$tag==1033 & cap$date=="2026-07-28"),]

# load reshape2 package to use function "melt"
library(reshape2)

# need to tell function which columns to focus on
day.to.melt <- day[,c(1,2,5:8)]

# melt function creates a "molten" data frame
# converts from wide format to long format 
# (where multiple measurement columns are stacked into key-value pairs)
meltday <- melt(day.to.melt,
                id=c("site", "primary"))

# reorder so all sites are grouped together and go down in date order 
# (ex shows every date of beach then every date of field, etc)
meltday <- meltday[order(meltday$site, meltday$primary, meltday$variable),]


# data checks for "cap"
# look for NAs & make sure every date in "cap"
# matches with date(called value) in "meltday"
summary(cap)
length(which(is.na(cap$date)))
length(which(is.na(cap$site)))
cap$date <- as.Date(cap$date)

# must be TRUE
all(cap$date %in% meltday$value)

# filled in blank "primary" column which were made in earlier code
# for every row within "cap"
# isites looks at the site present at each row
# idays looks at "meltday" to determine secondary and primary values 
#for each site
# irow creates row for every instance where site in metlday 
# matches date in cap
# last portion of code links everything together
for(i in 1:nrow(cap)){
  isite <- cap$site[i]
  idays <- meltday[meltday$site==isite,]
  irow <- which(idays$value == cap$date[i])
  cap$primary[i] <- idays$primary[irow]
}

# want only first occasion of when individual was seen in primary so not double counting
cap.filtered <- cap[!duplicated(cap[c("tag", "primary")]), ]

# creating column where is male =false and if female =true
# this is to make totaling easier
cap.filtered$is.female <- ifelse(cap.filtered$sex=="f", TRUE, FALSE)
cap.filtered$is.male <- ifelse(cap.filtered$sex=="m", TRUE, FALSE)

# need to remove blanks present in sex column
cap.filtered$sex[cap.filtered$sex==""] <- NA
cap.filtered <- cap.filtered[!is.na(cap.filtered$sex),]

sex.ratios <- aggregate(is.female~site+primary, cap.filtered, sum)
sex.ratios$is.male <- aggregate(is.male~site+primary, cap.filtered, sum)$is.male
sex.ratios$total.ind <- aggregate(tag~site+primary, cap.filtered, length)$tag
sex.ratios$ratios <- sex.ratios$is.female / sex.ratios$total.ind
sex.ratios

sex.ratios$urban.level <- site.dat$type[match(sex.ratios$site,
                                               site.dat$site)]

sex.ratios$primary.fac <- factor(sex.ratios$primary, ordered=TRUE)

# plotting
colors <- c("beach.rural" = "forestgreen", "gate.rural" = "forestgreen", "hunt.rural" = "forestgreen",
            "field.suburban" = "firebrick3", "nance.suburban" = "firebrick3", "noon.suburban" = "firebrick3")


boxplot(ratios~site+urban.level, data=sex.ratios, 
        ylab="Proportion of Females", xlab="Urbanization Level", drop=TRUE,
        col=colors, names=c("Beach", "Gate", "Hunt", 
                            "Field Station", "Nance", "Noon"), ylim=c(0,0.7),
        main = "Sex Ratio versus Urbanization Level")

abline(h=0.5, col="darkblue", lty=2, lwd=2)

legend("topright", legend=c("Rural", "Suburban"), fill=c("forestgreen", "firebrick3"), 
       title="Urban Level", bty="y")



## Binomial GLM
# adding - effect of one predictor does not depend on other
# multiplying - includes interactions b/w variables (effect of one predictor can change across levels of other)
mod01 <- glm(ratios~urban.level, data=sex.ratios, family=binomial, weights=sex.ratios$total.ind)
mod02 <- glm(ratios~primary, data=sex.ratios, family=binomial, weights=sex.ratios$total.ind)
mod03 <- glm(ratios~site, data=sex.ratios, family=binomial, weights=sex.ratios$total.ind)
mod04 <- glm(ratios~urban.level+primary, data=sex.ratios, family=binomial, weights=sex.ratios$total.ind)
mod05 <- glm(ratios~urban.level*primary, data=sex.ratios, family=binomial, weights=sex.ratios$total.ind)
summary(mod01)
summary(mod02)
summary(mod03)
summary(mod04)
summary(mod05)

## Binomial mixed effects models
library(lme4)
mod06 <- glmer(ratios~urban.level+(1|site), data=sex.ratios, family=binomial, weights=sex.ratios$total.ind)
summary(mod06)

mod08 <- glm(ratios~primary.fac, data=sex.ratios, family=binomial, weights=sex.ratios$total.ind)
mod10 <- glm(ratios~urban.level+primary.fac, data=sex.ratios, family=binomial, weights=sex.ratios$total.ind)
mod11 <- glm(ratios~urban.level*primary.fac, data=sex.ratios, family=binomial, weights=sex.ratios$total.ind)
summary(mod08)
summary(mod10)
summary(mod11)

# this is a model with no intercept which estimates a separate log-oods parameter for each site
# coefficent of 0 indicated a 50:50 ratios
# negative coefficient indicates more males than female
# positive coefficient indicates more females than males
mod12 <- glm(ratios~site - 1, data=sex.ratios, family=binomial, weights=sex.ratios$total.ind)
summary(mod12)

# this is a model with no intercept which estimates a separate log-oods parameter for each site
# coefficent of 0 indicated a 50:50 ratios
# positive coefficient indicates more males than female
# negative coefficient indicates more females than males

mod13 <- glm(cbind(is.male, is.female)~site - 1, family=binomial, data=sex.ratios)
summary(mod13)

###################################################################################

## calculating sex ratios just by site for full season ##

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
# if by primary session, can fit multiple models or could make session number a random effect?
# what about hunt though if using primary sessions?

