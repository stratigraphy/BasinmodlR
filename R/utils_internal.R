# Internal helpers shared by the modules

# Sums or means of x within the groups of g, in the sorted order of the groups; the result is the
# one-dimensional named array that tapply(x, g, sum) gives, built with a loop
.group_stat <- function(x, g, fun = sum) {
  lv <- sort(unique(g))
  out <- numeric(length(lv))
  for (k in seq_along(lv)) {
    out[k] <- fun(x[which(g == lv[k])])
  }
  array(out, dim = length(lv), dimnames = list(as.character(lv)))
}
