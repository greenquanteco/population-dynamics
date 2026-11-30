### trying stuff with SMT2026 data ###
# everything running without errors
# but data at end returns NULL

## will need to make new cmat with just peles !!
## code for creating cmat is in script "make-capture-history.R"

# call in data sets (original excel sheets in SMT 2026 Grid Data)
cap <- read.csv("capture-events.csv")
day <- read.csv("session-days.csv")
ind <- read.csv("capture-individuals.csv")
site.dat <- read.csv("site-metadata.csv")
cmat <- read.csv("capture-history-matrix.csv")

## call in RMark
library(RMark)

## creating time interval
# changing primary to 4 to test code, should be 5
n_primary <- 4
n_secondary <- 4

build_time_intervals <- function(n_primary, n_secondary) {
  block     <- c(rep(0, n_secondary - 1), 1)
  intervals <- rep(block, n_primary)
  intervals[-length(intervals)]
}

time_intervals <- build_time_intervals(n_primary, n_secondary)
time_intervals

# 0 0 0 1 0 0 0 1 0 0 0 1 0 0 0 1 0 0 0

# need to create an individual-specific time interval matrix 
# because hunt has different time interval lengths


## organizing code into proper formatting

# need to delete tag column for creating character string
# but want to also keep original
cmat.str <- cmat
cmat.str$X <- NULL

# delete neg tags from ind
ind <- ind[ind$tag > 0,]

# remove tags 1055 and 1082 because 
#they are marked as two different species
# in original data sheets
ind <- ind[!ind$tag %in% c(1055, 1082),]

# adding site to cap
cap$site <- ind$site[match(cap$tag, ind$tag)]

# remove a possible duplicate, based on
# coin flip which entry from that day to keep
cap <- cap[-which(cap$date=="2026-07-22" & cap$tag==1065)[1],]

# remove any rows where site column is NA (issue for if individual does not have
# tag number to link to site)
cap <- cap[!is.na(cap$site),]

# remove entry for tag 1033 because it was recorded as different site (noon) than its actual
# site location (field)
cap <- cap[-which(cap$tag==1033 & cap$date=="2026-07-28"),]

# need to add urban level to ind so can add to ch_df
ind$site.type <- site.dat$type[match(ind$site, site.dat$site)]

# sort ind by tag number so it matches order in cmat
ind <- ind[order(ind$tag),]

# uses cmat to create string of capture histories and places strings together in a data frame
ch_strings <- apply(cmat.str, 1, paste, collapse = "")
ch_df <- data.frame(ch = ch_strings, stringsAsFactors = FALSE)


# changes column name of ch_strings to just ch 
# adding tag, site, and urban level as individual covariates
ch_df <- data.frame(
  ch             = ch_strings,
  tag   = cmat$X,
  site = ind$site,
  urban.level =ind$site.type,
  stringsAsFactors = FALSE
)

# making copy of ch_df 
ch_df.2 <- ch_df

# need to remove NAs from Hunt tags
# do this by keeping only last 16 characters in ch
# for all rows where site is hunt
#ch_df$ch <- ifelse(
 # ch_df$site =="hunt",
 # substr(ch_df$ch, nchar(ch_df$ch) - 15, nchar(ch_df$ch)),
  #ch_df$ch
#)

# removing first occasion for all sites to test code
ch_df.2$ch <- substr(ch_df.2$ch, nchar(ch_df.2$ch) - 15, nchar(ch_df.2$ch))

# need to remove any individuals with no captures after first session was removed
is_all_zeros <- sapply(ch_df.2, grepl, pattern = "^0+$")
ch_df.2 <- ch_df.2[!apply(is_all_zeros, 1, any), , drop = FALSE]

## trouble shooting

# make sure ch lengths are all 20
nchar(ch_df.2$ch)
any(ch_df.2$ch=="0000000000000000")
ch_df.2$urban.level <- factor(ch_df.2$urban.level)
ch_df.2$urban.num <- as.numeric(ch_df.2$urban.level)

## try and run model
# input into MARK
rd_processed <- process.data(
  ch_df.2[,c(1,5)],
  model          = "Robust",
  time.intervals = time_intervals
)

rd_ddl <- make.design.data(rd_processed)

rd_fit <- mark(
  rd_processed,
  rd_ddl,
  model.parameters = list(
    S                = list(formula = ~ urban.num),
    p                = list(formula = ~ 1),
    GammaPrime       = list(formula = ~ 1),
    GammaDoublePrime = list(formula = ~ 1)
  ),
  output = FALSE,
  silent = TRUE
)

rd_fit$results$beta
str(rd_fit$results)
names(rd_fit)

############################################################################

### doing same process but for PELE data only ###
cmat.pele <- read.csv("pele-capture-history-matrix.csv")

## creating time interval
# changing primary to 4 to test code, should be 5
n_primary <- 4
n_secondary <- 4

build_time_intervals <- function(n_primary, n_secondary) {
  block     <- c(rep(0, n_secondary - 1), 1)
  intervals <- rep(block, n_primary)
  intervals[-length(intervals)]
}

time_intervals <- build_time_intervals(n_primary, n_secondary)
time_intervals

# 0 0 0 1 0 0 0 1 0 0 0 1 0 0 0 1 0 0 0

# need to create an individual-specific time interval matrix 
# because hunt has different time interval lengths


## organizing code into proper formatting

# need to delete tag column for creating character string
# but want to also keep original
cmat.str <- cmat.pele
cmat.str$X <- NULL

# need to create new ind with just pele
ind.pele <- ind[which(ind$species=="PELE"),]

# delete neg tags from ind
ind.pele <- ind.pele[ind.pele$tag > 0,]

# remove tags 1055 and 1082 because 
#they are marked as two different species
# in original data sheets
ind.pele <- ind.pele[!ind.pele$tag %in% c(1055, 1082),]

# adding site to cap
cap$site <- ind.pele$site[match(cap$tag, ind.pele$tag)]

# remove a possible duplicate, based on
# coin flip which entry from that day to keep
cap <- cap[-which(cap$date=="2026-07-22" & cap$tag==1065)[1],]

# remove any rows where site column is NA (issue for if individual does not have
# tag number to link to site)
cap <- cap[!is.na(cap$site),]

# remove entry for tag 1033 because it was recorded as different site (noon) than its actual
# site location (field)
cap <- cap[-which(cap$tag==1033 & cap$date=="2026-07-28"),]

# need to add urban level to ind so can add to ch_df
ind.pele$site.type <- site.dat$type[match(ind.pele$site, site.dat$site)]

# sort ind by tag number so it matches order in cmat
ind.pele <- ind.pele[order(ind.pele$tag),]

# uses cmat to create string of capture histories and places strings together in a data frame
ch_strings <- apply(cmat.str, 1, paste, collapse = "")
ch_df <- data.frame(ch = ch_strings, stringsAsFactors = FALSE)


# changes column name of ch_strings to just ch 
# adding tag, site, and urban level as individual covariates
ch_df <- data.frame(
  ch             = ch_strings,
  tag   = cmat.pele$X,
  site = ind.pele$site,
  urban.level =ind.pele$site.type,
  stringsAsFactors = FALSE
)

# making copy of ch_df 
ch_df.2 <- ch_df

# need to remove NAs from Hunt tags
# do this by keeping only last 16 characters in ch
# for all rows where site is hunt
#ch_df$ch <- ifelse(
# ch_df$site =="hunt",
# substr(ch_df$ch, nchar(ch_df$ch) - 15, nchar(ch_df$ch)),
#ch_df$ch
#)

# removing first occasion for all sites to test code
ch_df.2$ch <- substr(ch_df.2$ch, nchar(ch_df.2$ch) - 15, nchar(ch_df.2$ch))

# need to remove any individuals with no captures after first session was removed
is_all_zeros <- sapply(ch_df.2, grepl, pattern = "^0+$")
ch_df.2 <- ch_df.2[!apply(is_all_zeros, 1, any), , drop = FALSE]

## trouble shooting

# make sure ch lengths are all 20
nchar(ch_df.2$ch)
any(ch_df.2$ch=="0000000000000000")
ch_df.2$urban.level <- factor(ch_df.2$urban.level)
ch_df.2$urban.num <- as.numeric(ch_df.2$urban.level)

## try and run model
# input into MARK
rd_processed <- process.data(
  ch_df.2[,c(1,5)],
  model          = "Robust",
  time.intervals = time_intervals
)

rd_ddl <- make.design.data(rd_processed)

# "s" represents survival
# "p" represents detection probability
# "gamma" refers to immigration - is kept as 1 for random immigration
rd_fit <- mark(
  rd_processed,
  rd_ddl,
  model.parameters = list(
    S                = list(formula = ~ urban.num),
    p                = list(formula = ~ urban.num),
    GammaPrime       = list(formula = ~ 1),
    GammaDoublePrime = list(formula = ~ 1)
  ),
  output = FALSE,
  silent = TRUE
)

# every parameter is given on logit scale along with standard error
# and confidence intervals

rd_fit$results$beta
str(rd_fit$results)
names(rd_fit)

### visualizing results ###

## step 1 - pulling coefficients out of beta table above - need slop and intercept
## step 2 - build covariate sequence and predict on logit scale - 
  # Make a vector of evenly spaced values covering the range of your covariate
## step 3 - get uncertainty using the delta method (deals with both intercept and slope)
  # That covariance term comes out of the model’s variance-covariance matrix (rd_fit$results$beta.vcv),
  #indexed by where the two parameters sit in the beta table.
## step 4 - put everything back together with plogis()

# survival as estimate of urban level


