load(file='Root.RData')
pi <- base::pi
d1bar <- function(N,m,s){
  summ <- 0
  for(k in 1:m){
    summ <- summ + N/3/(N-1)*(s[k]^2-1)/s[k]
  }
  return(floor(summ))
}
d2bar <- function(N,m,s){
  summ <- 0
  for(k in 1:m){
    summ <- summ + N/(N-1)*(s[k]^2-1)/6
  }
  return(floor(summ))
}
f <- function(x,m){
  a = (besselJ(root[m,1]*abs(x),m/2))^2
  b = (1-x^2)*(abs(x))^m
  return(a/b)
}
ff <- function(t,u,m){
  v = m/2-1
  r = root[m,1]/pi
  return( 2*(t/(2*pi*r))^v*f(t/(2*pi*r),m)/(besselJ(t,v))^2*besselJ(t*u,v)/u^v)
}
fhat <- function(x,m){
  r = root[m,1]/pi
  v = m/2-1
  a = root[m,]
  summ = 0
  for(i in 1:10000){
    summ = summ + ff(as.numeric(a[i]),x/r,m)
  } 
  summ = summ + 2*gamma(v+2)/(pi*r)^v*(root[m,1]/2)^m/gamma(m/2+1)^2
  return(summ/(2*pi*r^(v+2)))
}
frho <- function(rho,N,m,s){
  r = root[m,1]/pi
  aa = 0
  A <- root[m,1]^m/gamma(m/2+1)^2/2^m/N
  for(l in 1:m){
    A <- A*(s[l]-1+rho)/rho
  }
  B <- pi^(m/2)/gamma(m/2+1)
  C <- 0
  for(l in 1:m){
    kmax = floor((s[l]-1+rho)*r/rho)
    for(k in 1:kmax){
      if(cos(2*k*pi/(s[l]-1+rho))==1){
        C=C+fhat(rho*k/(s[l]-1+rho),m)
      }
      else{
        C=C+fhat(rho*k/(s[l]-1+rho),m)*(1-cos(2*k*pi*s[l]/(s[l]-1+rho)))/(1-cos(2*k*pi/(s[l]-1+rho)))/s[l]^2
      }
    }
  }
  return(A-B-2*C)
}
d2star <- function(N,m,s){
  Nall <- prod(s)
  if(N>Nall){
    return(0)
  }else if(N>=floor((Nall+3)/2)){
    return(1)
  }
  else{
    for(rho in 1:d2bar(N,m,s)){
      if(frho(sqrt(rho),N,m,s)<0){
        return(rho-1)
      }
    }
    return(d2bar(N,m,s))
  }
}
d1star <- function(N,m,s){
  Nall <- prod(s)
  if(N>Nall){
    return(0)
  }else if(N>=floor((Nall+3)/2)){
    return(1)
  }
  else{
    d <- d2star(N,m,s)
    return(min(floor(sqrt(m*d)),d1bar(N,m,s)))
  }
}

#Example
N <- 72
m <- 4
s <- c(3,4,6,9)
d1bar(N, m, s)
d2bar(N, m, s)
d1star(N, m, s)
d2star(N, m, s)
