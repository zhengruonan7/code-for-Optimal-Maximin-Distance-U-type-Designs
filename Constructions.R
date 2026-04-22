D_m <- function(m){
  all_vectors <- expand.grid(rep(list(0:1), m))
  
  even_sum_rows <- rowSums(all_vectors) %% 2 == 0
  result_matrix <- as.matrix(all_vectors[even_sum_rows, ])
  
  rownames(result_matrix) <- NULL
  colnames(result_matrix) <- NULL
  
  return(result_matrix)
}
A_m <- function(m){
  return(rbind(rep(0,m), rep(1,m)))
}
construction1 <- function(C, m, q, s){
  N <- dim(C)[1]
  D <- matrix(0,0,m)
  for(i in 1:N){
    v <- C[i,]
    candidate_list <- lapply(v, function(x) {
      candidates <- which( (0:(s-1)) %% q == x ) - 1
      return(candidates)
    })
    D <- rbind(D, as.matrix(expand.grid(candidate_list)))
  }
  return(D)
}
construction2 <- function(C, m, q, s, lambda){
  D <- construction1(C, m, q, s)
  row_sums <- rowSums(D)
  valid_rows <- row_sums %% (lambda*q) == 0
  result <- D[valid_rows, , drop = FALSE] 
  rownames(result) <- NULL 
  return(result)
}

#Example 1
C <- rbind(rep(0,6), rep(1,6), rep(2,6))
D_C1 <- construction1(C, 6, 3, 6)
D_C2 <- construction2(C, 6, 3, 6, 2)
c(dim(D_C1), min(dist(D_C1, method = 'manhattan')), min(dist(D_C1))^2)
c(dim(D_C2), min(dist(D_C2, method = 'manhattan')), min(dist(D_C2))^2)

#Example 2
C <- A_m(4)
D_C1 <- construction1(C, 4, 2, 6)
c(dim(D_C1), min(dist(D_C1, method = 'manhattan')), min(dist(D_C1))^2)

#Example 3
C <- D_m(3)
D_C1 <- construction1(C, 3, 2, 6)
c(dim(D_C1), min(dist(D_C1, method = 'manhattan')), min(dist(D_C1))^2)