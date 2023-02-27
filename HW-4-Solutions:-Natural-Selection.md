# HW 4, Selection 
1. Create (a) phase plane and (b) allele frequency through time graphs for heterozygote disadvantage.

Use W11 = 1.0, W12 = 0.75, W22 = 0.9


##phase plane diagram for Het disadvantage

```
p <- seq(from=0, to=1, length.out=100)
q <- 1-p # just to make things easy to write

# Equal homozygote fitnesses
w11 <- 1
w12 <- .75
w22 <- .9
wbar <- w11*p^2 + w12*2*p*q + w22*q^2
# here r will compute a mean fitness for each pair of allele frequencies in the vectors p and q
Dp <- p*q*(p*(w11-w12)+q*(w12-w22))/wbar
plot(p,Dp, type="l", main="Phase diagram for Heterozygote Disadvantage", lwd=2, ylab=expression(Delta~italic(p)), xlab=expression(italic(p)), ylim=c(-0.03, 0.03))
abline(h=0, lty=2)

# alllele frequency through time 

# choose a starting allele frequency
p <- 0.03
# choose a number of generations
gens <- 50
# admission: I am choosing values I know will give us a nice graph without having to loop through too many generations

# choose a fitness set
w11 <- 1
w12 <- .75
w22 <- 0.9
# initialize a vector for the mean fitness: remember this needs to change every generation
Wbar <- numeric()
# loop through generations
for(i in 1:gens){
  Wbar[i] <- w11*p[i]^2+w12*2*p[i]*(1-p[i])+w22*(1-p[i])^2
  p[i+1] <- (p[i]^2*w11 + p[i]*(1-p[i])*w12)/Wbar[i]
}
plot(0:gens,p, type="l", xlab="Generation", ylab="Allele frequency", main="Heterozygote disadvantage", ylim=c(0,1))

# what is the equilbrium again?
abline(h=.5, lty=3, lwd=2, col="darkgreen")

# now several initial allele frequencies
p <- 0.2
for(i in 1:gens){
  Wbar[i] <- w11*p[i]^2+w12*2*p[i]*(1-p[i])+w22*(1-p[i])^2
  p[i+1] <- (p[i]^2*w11 + p[i]*(1-p[i])*w12)/Wbar[i]
}
lines(0:gens,p)
p <- 0.6
for(i in 1:gens){
  Wbar[i] <- w11*p[i]^2+w12*2*p[i]*(1-p[i])+w22*(1-p[i])^2
  p[i+1] <- (p[i]^2*w11 + p[i]*(1-p[i])*w12)/Wbar[i]
}
lines(0:gens,p)

p <- 0.99
for(i in 1:gens){
  Wbar[i] <- w11*p[i]^2+w12*2*p[i]*(1-p[i])+w22*(1-p[i])^2
  p[i+1] <- (p[i]^2*w11 + p[i]*(1-p[i])*w12)/Wbar[i]
}
lines(0:gens,p)
```

2. For relative fitness (wij=Wij/Wmax), (a) what values of h correspond to heterozygote advantage? (b) What values of h correspond to heterozygote disadvantage?

#ht advantage
 #strong selection coefficient would lead to a decrease in one alllele (A1 or A2), thus heterzygote disadvanatge; h < 0
#weak selection coefficient would lead to stable state = het advanatage, 
#h > 1
 


3. Here I will put the code once, if you would like to attempt the bonus bonus, I would add the code for finding the amount of times the allele is fixed / loss at the end of each condition. 

Replicate the simulations of selection and drift for a brand new mutation. Use 200 reps and four different population sizes to produce 4 graphs (N = 10000, N=1000, N = 100, N= 10)

### selection function code 
run this function once and you will be good for all 16 conditions

```
selection.fn <- function(p, s, h, N, gen, reps){
  p0 <- p
  sims <- matrix(nrow=gen+1,ncol=reps)
  # convert to w's
  w11 <- 1
  w12 <- 1+h*s
  w22 <- 1+s
  
  pe <- p0
  qe <- 1-pe
  for(i in 1:gen){
    pe[i+1] <- (w22*pe[i]^2 + w12*pe[i]*qe[i])/(w22*pe[i]^2+w12*2*pe[i]*qe[i]+w11*qe[i]^2)
    qe <- 1-pe
  }
  
  for(j in 1:reps){
    p<- p0
    q <- 1-p
    for(i in 1:gen){
      # expected allele frequency after selection
      p_sel <- (w22*p[i]^2 + w12*p[i]*q[i])/(w22*p[i]^2+w12*2*p[i]*q[i]+w11*q[i]^2)
      # random draw of alleles
      k <- rbinom(n=1, size=2*N, prob=p_sel)
      p <- c(p,k/(2*N))
      q <- 1-p
    }
    sims[,j] <- p
  }
  list(expected=pe, simulated=sims)
}
```
### Now onto the 16 conditions..

```
set.seed(42)

# initial allele frequency with a mutation (1/2N) 

sim10000 <- selection.fn(p=1/20000, s= 0.1, h=0.5, N=10000, gen=100, reps=200)
sim1000 <- selection.fn(p=1/2000, s=0.1, h=0.5, N=1000, gen=100, reps=200)
sim100 <- selection.fn(p=1/200, s=0.1, h=0.5, N=100, gen=100, reps=200)
sim10 <- selection.fn(p=1/20, s=0.1, h=0.5, N=10, gen=100, reps=200)

# initialize plot
plot(x=NULL, y=NULL, xlim=c(0,100), ylim=c(0,1), xlab="Generation", ylab="Allele frequency", main="Positive selection and drift")
par(mfrow=c(2,2), mar=c(2,2,0,0))

plot(x=NULL, y=NULL, xlim=c(0,100), ylim=c(0,1))
for(i in 1:100){
  lines(sim10000$sim[,i])
}
lines(sim10000$exp, col="red", lwd=2)
text(10,0.95, "N=10,000")

plot(x=NULL, y=NULL, xlim=c(0,100), ylim=c(0,1))
for(i in 1:100){
  lines(sim1000$sim[,i])
}
lines(sim1000$exp, col="red", lwd=2)
text(10,0.95, "N=1,000")

plot(x=NULL, y=NULL, xlim=c(0,100), ylim=c(0,1))
for(i in 1:100){
  lines(sim100$sim[,i])
}
lines(sim100$exp, col="red", lwd=2)
text(10,0.95, "N=100")

plot(x=NULL, y=NULL, xlim=c(0,100), ylim=c(0,1))
for(i in 1:100){
  lines(sim10$sim[,i])
}
lines(sim10$exp, col="red", lwd=2)
text(10,0.95, "N=10")
```
![HW4_Q3](https://user-images.githubusercontent.com/111791659/221650544-1a446e34-3530-4e1a-9af5-be77d42ce6f5.jpeg)



## now find out how many times mutation was lost / fixed

```
sum(sim10000$sim[101,]==1)
## [1] 0
sum(sim1000$sim[101,]==1)
## [1] 0
sum(sim100$sim[101,]==1); sum(sim100$sim[101,]==0)
## [1] 4
## [1] 173
sum(sim10$sim[101,]==1); sum(sim10$sim[101,]==0)
## [1] 24
#[1] 176

### these numbers could be slightly different if we didn't set the seed the same. I kept it consistent with Dr. F notes.

```


#4. Same as #3 but with a starting allele frequency of 0.5 and selection coeficient: s = 0.25 (4 graphs)


```
# initial allele frequency with a mutation
p0 <- .5
# population size
sim10000 <- selection.fn(p=p0, s= 0.25, h=0.5, N=10000, gen=100, reps=200)
sim1000 <- selection.fn(p=p0, s=0.25, h=0.5, N=1000, gen=100, reps=200)
sim100 <- selection.fn(p=p0, s=0.25, h=0.5, N=100, gen=100, reps=200)
sim10 <- selection.fn(p=p0, s=0.25, h=0.5, N=10, gen=100, reps=200)

# initialize plot
plot(x=NULL, y=NULL, xlim=c(0,100), ylim=c(0,1), xlab="Generation", ylab="Allele frequency", main="Positive selection and drift")
par(mfrow=c(2,2), mar=c(2,2,0,0))

plot(x=NULL, y=NULL, xlim=c(0,100), ylim=c(0,1))
for(i in 1:100){
  lines(sim10000$sim[,i])
}
lines(sim10000$exp, col="red", lwd=2)
text(10,0.95, "N=10,000")

plot(x=NULL, y=NULL, xlim=c(0,100), ylim=c(0,1))
for(i in 1:100){
  lines(sim1000$sim[,i])
}
lines(sim1000$exp, col="red", lwd=2)
text(10,0.95, "N=1,000")

plot(x=NULL, y=NULL, xlim=c(0,100), ylim=c(0,1))
for(i in 1:100){
  lines(sim100$sim[,i])
}
lines(sim100$exp, col="red", lwd=2)
text(10,0.95, "N=100")

plot(x=NULL, y=NULL, xlim=c(0,100), ylim=c(0,1))
for(i in 1:100){
  lines(sim10$sim[,i])
}
lines(sim10$exp, col="red", lwd=2)
text(10,0.95, "N=10")

```


![HW4_Q4](https://user-images.githubusercontent.com/111791659/221651613-42cf51db-2aa1-44c2-a038-4e39b192b066.jpeg)

and then.. how many times does the advantage allele get lost / fixed in each population size...
```
sum(sim10000$sim[101,]==1)
## [1] 180
sum(sim1000$sim[101,]==1)
## [1] 190
sum(sim100$sim[101,]==1); sum(sim100$sim[101,]==0)
## [1] 200
## [1] 0
sum(sim10$sim[101,]==1); sum(sim10$sim[101,]==0)
## [1] 185 fixed, 15 lost

```

#5. Same as #4, but s = 0.05
#same code, just change S and save 

![HW4_Q5](https://user-images.githubusercontent.com/111791659/221652315-9ace73af-45fc-44ee-962c-f2b6b20172f8.jpeg)

```

sum(sim10000$sim[101,]==1)
## [1] 0
sum(sim1000$sim[101,]==1)
## [1] 0
sum(sim100$sim[101,]==1); sum(sim100$sim[101,]==0)
## [1] 76
## [1] 1
sum(sim10$sim[101,]==1); sum(sim10$sim[101,]==0)
## [1] 119 fixed, 79 lost

```

#BONUS: Same as #4, and #5, but s = -0.05
#same code, just change S and save
![HW4_QB1](https://user-images.githubusercontent.com/111791659/221653021-eaa9dba9-783e-4eaf-ad2b-cafa9f038a31.jpeg)

```


sum(sim10000$sim[101,]==1)
## [1] 0
sum(sim1000$sim[101,]==1)
## [1] 0
sum(sim100$sim[101,]==1); sum(sim100$sim[101,]==0)
## [1] 0
## [1] 93
sum(sim10$sim[101,]==1); sum(sim10$sim[101,]==0)
## [1] 84 fixed, 115 lost

```



#BONUS BONUS: For each of the above (16 conditions) how many times was the new allele fixed and how many times was it lost? 
##how many times was mutation lost or fixed

I put this within each condition above