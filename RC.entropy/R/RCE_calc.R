
## does not consider distances between 2 points, as long as their distance is less than dist

#' @importFrom magrittr %>%

count_coocurrences <- function(z, dist){

  data <- z

  ct <- as.vector(data$marks$marks.cat) # vector of the categories for all the points in partitions_sel
  I = length(table(ct)) # total number of categories observed in partitions_sel
  coocs_theo <- (I*I +I)/2 # maximum number of different possible co-occurences that could be observed for m=2

  # 1-3. find the pairs of distinct points at a distance of at most dist, each pair listed once,
  # and keep those whose two points fall in the same partition (no n-by-n matrix is built)
  close <- spatstat.geom::closepairs(data, rmax = dist, twice = FALSE, what = "indices")
  in_g <- data$marks$marks.partition
  same <- in_g[close$i] == in_g[close$j] # TRUE where both points of the pair are in the same partition
  coocs <- cbind(close$i[same], close$j[same]) # one row per co-occurrence: indices of the two points

  # 4. find the marks of the points in each co-occurrence
  ct1 <- ct[coocs[,1]] # position in row of all-vs-all matrix
  ct2 <- ct[coocs[,2]] # position in column of all-vs-all matrix
  ord_ct1 <- pmin(ct1, ct2)
  ord_ct2 <- pmax(ct1, ct2)
  ct_pairs <- paste(ord_ct1, ord_ct2, sep=" <-> ") # this is to order so that cat1-cat2 and cat2-cat1 both are counted as cat1-cat2
  #table(ct_pairs) #check

  # 5. make a vector of partition ids for each non zero values in coocs_byg
  cp <- as.vector(data$marks$marks.partition)
  g <- cp[coocs[,1]] # position in row of all-vs-all matrix # (sum(g == cp[coocs[,2]]) == length(ct_pairs)) # Returns TRUE, no need to order
  ct_pairs_byg <- data.frame(ct_pairs, ord_ct1, ord_ct2, g)
  #print(ct_pairs_byg)

  count_p_g <- ct_pairs_byg %>%
    dplyr::group_by(ct_pairs,ord_ct1, ord_ct2,g) %>% dplyr::summarize(n = n())

  return(count_p_g)
}

prep_b4_calc_H <- function(df, rep_sim, min_coocs){

  df["n"] <- df[rep_sim]
  df[rep_sim] <- NULL

  #remove pairs that have no occurences across all g's
  #start by identifying pairs with no occurences for safekeeping
  df_miss <- df %>% dplyr::filter(sum_n == 0)
  nb_pairs_miss <- length(unique(df_miss$ct_pairs))
  df <- df %>% dplyr::filter(sum_n >0)
  nb_pairs <- length(unique(df$ct_pairs))

  # Apply the minimum to observed counts before adding pseudocounts
  df <- df %>% dplyr::filter(sum_n >= min_coocs)

  # replace NA's by 0 to prepare to add 1
  df$n[is.na(df$n)] <- 0

  #identify edge case of pairs not occuring in at least one partition
  undist <- df %>% dplyr::filter( n == 0)
  uneven_pairs_ls <- unique(undist$ct_pairs)

  # add 1 to occurence to each partition where there the pair does not occur in at least one partition
  df$n_mod <- df$n +  (df$ct_pairs %in% uneven_pairs_ls)
  rm(undist, uneven_pairs_ls)

  # recalculate total occurences per pair
  ncoocs_by_ctpairs <-  df[,c("ct_pairs", "n_mod")] %>% # Count the total number of cells from each co-occurence (across all partitions)
    dplyr::group_by(ct_pairs) %>% dplyr::summarise(sum_n_mod= sum(n_mod))
  df <- dplyr::inner_join(df, ncoocs_by_ctpairs, by="ct_pairs")

  df["n"] <- df["n_mod"]
  df["sum_n"] <- df["sum_n_mod"]
  df["n_mod"] <- NULL
  df["sum_n_mod"] <- NULL

  return(df)
}

counts_to_H <- function(df, T_all){

  T_star <- T_all[[2]]
  T_tot <- T_all[[3]]

  df$p = df$n / df$sum_n
  df$plogtg_p = df$p * log(df$Tg / df$p)

  dec_H_r <- df %>%
    dplyr::group_by(ct_pairs) %>% dplyr::summarise(Hr = sum(plogtg_p))

  dec_H_r$Hr_rel <- (dec_H_r$Hr - log(T_star)) / (log(T_tot) - log(T_star))

  return(list(df, dec_H_r))
}


