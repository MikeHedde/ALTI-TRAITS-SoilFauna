suppressPackageStartupMessages(library(data.table));source("R/trait_robustness_core.R");source("R/functional_profile_core.R")
stopifnot(fp_presence(10,0,5)==0,fp_presence(10,10,5)==1,fp_presence(10,1,5)==.5,is.na(fp_presence(4,1,5)))
stopifnot(is.na(fp_mom(rep(1,20))["skew"]),is.finite(fp_mom(1:20)["skew"]))
message("FUNCTIONAL PROFILE SMOKE SUCCESS")
