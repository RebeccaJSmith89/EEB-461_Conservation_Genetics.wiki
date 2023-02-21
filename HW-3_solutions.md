# drift homework

##Q1: For a population size of 100 and 100 generations and 500 replicates, show the graph of allele frequency over time when the starting allele frequency is 0.25, 0.5, and 0.75 (Three graphs, each with 500 lines). ALSO compute the average allele frequency at the end of 100 generations (three averages). Does this confirm that the average allele frequency is about equal to the initial allele frequency?


set seed to make random replicates reproducible

```
set.seed(4)

# set population size
N <- 100
# set starting allele frequency
p1<-0.5
# set a number of generations to simulate
gens <- 100
# set a number of replicate simulations to run
reps <- 500
colors<-rainbow(reps)
# initial population
nA2 <- round(2*N*p1)
nA1 <- 2*N-nA2
pop1 <- c(rep("A1",nA1),rep("A2", nA2))

# create object to store final allele frequencies
freqs1 <- numeric()
# create plot to illustrate allele frequencies over time
plot(x=NULL, y=NULL, xlim=c(0,gens),ylim=c(0,1), xlab="generation", ylab="allele frequency")

# loop through replicates:
for(i in 1:reps){
  p <- p1
  pop <- pop1
  # loop through generations:
  for(j in 1:gens){
    newpop <- sample(pop, size=length(pop), replace=TRUE)
    newp <- sum(newpop=="A2")/length(newpop)
    p<-c(p, newp)
    pop<- newpop
  }
  freqs1[i] <- p[gens]
  lines(x=0:gens, y=p, lwd=2, col=colors[i])
}
table(freqs1)
mean((freqs1))# at starting p=.25, then mean p (after 500reps/100 gens) =.248 so basically same as starting

#starting p=.5 mean = .499
#starting p=.75 mean =.73

```
You should be able to either copy/paste code in R and or just change the p1 to .25 and then .75; be sure to save your mean p frequency (and plot) after each starting frequency loop.
Compare your results from all 3 runs. What trend do you see? Is your mean frequency close to the starting allele frequency? You've just demonstrated that after 100 generations of a population (lets just say brook trout :) ), the starting average allele frequency is still about the same as what we started with. 

#q2: 2) Using those simulations, which allele is most likely to be lost when p < 0.5 and which when p > 0.5? (Let p be the frequency of A1 and 1-p the frequency of A2)

```

#p>.5; A2 gets lost
sum(freqs1==0)/reps #.01
sum(freqs1==1)/reps #.298

#p<.5; A1 gets lost

```
Add this code to each run from previous question. What are you seeing... talk this through. If p = A1, and we start with an allele frequency of greater than 0.5, then the A1 allele gets fixed in the population 30% of the time, over 100 generations. If p starts off with an allele frequency less than 0.5, then A2 gets fixed, and A1 gets lost, most of the time, over 100 generations.

## Q3  Repeat the simulations for p = 0.25 with two different population sizes: N=50 and N=500. How does population size affect the fixation rate?

```
# set seed to make random replicates reproducible
set.seed(4)
# set population size
N <- 50
# set starting allele frequency
p1<-0.25
# set a number of generations to simulate
gens <- 100
# set a number of replicate simulations to run
reps <- 500
colors<-rainbow(reps)
# initial population
nA2 <- round(2*N*p1)
nA1 <- 2*N-nA2
pop1 <- c(rep("A1",nA1),rep("A2", nA2))

# create object to store final allele frequencies
freqs <- numeric()
# create plot to illustrate allele frequencies over time
plot(x=NULL, y=NULL, xlim=c(0,gens),ylim=c(0,1), xlab="generation", ylab="allele frequency")

# loop through replicates:
for(i in 1:reps){
  p <- p1
  pop <- pop1
  # loop through generations:
  for(j in 1:gens){
    newpop <- sample(pop, size=length(pop), replace=TRUE)
    newp <- sum(newpop=="A2")/length(newpop)
    p<-c(p, newp)
    pop<- newpop
  }
  freqs[i] <- p[gens]
  lines(x=0:gens, y=p, lwd=2, col=colors[i])
}
table(freq1)
mean((freqs))

sum(freqs==0)/reps 
sum(freqs==1)/reps
```
Change N and compare plots. What is drift doing to our average allele frequency when we change the population size? Does it change which allelel gets lost or fixed? 

##Q4 Graph the expected decay of heterozygosity (without mutation) for N=50, N=100, and N=500 (Three lines on one graph). Set H0 to 0.5 and number of generations to 100. Label the graph so we can see how population size affects the loss of diversity.

```

# specify an arbitary number of generations to look at
gens <- 100
# specify an arbitrary population size
N <- c(50, 100, 500)
# specify a starting gene diversity
H0 <- 0.5
# Create an object to hold the gene diversities for all generations
Ht <- matrix(ncol=3, nrow=gens+1)
Ht[1,]<- rep(H0,3)
head(Ht)

# loop through generations
for(i in 1:gens){
  Ht[i+1,] <- (1-1/(2*N))*Ht[i,]
}
# because we started with generation zero
generations <- 0:gens
# now plot
plot(generations, Ht[, 1], ylim= c(.1,.6), type="l", main="Decay of heterozygosity", lwd=2, col= "purple")
lines(generations, Ht[, 2], lwd=2, col="green")
lines(generations, Ht[,3], lwd=2, col="blue")
text(x=20, y=.3, "N=50")
text(x=80, y=.4, "N=100")
text(x=80, y=.55, "N=500")

```

![Hw3_drift_q4](https://user-images.githubusercontent.com/111791659/220381266-ab010c35-d3c0-4070-8df5-5aa383e7523d.jpeg)

## Dr. Fitzpatrick's approach to this question

```
# specify an arbitary number of generations to look at
gens <- 100
# specify an arbitrary population size
N <- 10
# specify a starting gene diversity
H0 <- 0.5
# Create an object to hold the gene diversities for all generations
Ht <- H0
# loop through generations
for(i in 1:gens){
  Ht[i+1] <- (1-1/(2*N))*Ht[i]
}
# because we started with generation zero
generations <- 0:gens
# now plot
plot(generations, Ht, type="l", main="Decay of heterozygosity for N=10")


# use stochistic simulations to compare expected value (above) to average across simulation replicates

# set population size to same as above (this is important!)
N <- 10
# set starting allele frequency to start with H = 0.5, the allele frequency must be 0.5
p1 <- 0.5
# set a number of generations to simulate
gens <- 100
# set a number of replicate simulations to run
reps <- 500

# create object to store heterozygosities
# To get an average across replicates, we have to save every replicate, so I like a matrix with rows=generations and columns=replicates
Hs <- matrix(nrow = gens+1, ncol = reps) # gens + 1 because we have set it up to add 100 generations onto the initial value
for(i in 1:reps){
  p <- p1
  Hs[1,i] <- 2*p1*(1-p1)
  for(j in 1:gens){
    k <- rbinom(n=1, size=2*N, prob=p[j]) #note we have to index p so we always use the current value
    f <- k/(2*N)
    p <- c(p, f)
    Hs[(j+1),i] <- 2*f*(1-f) # save the new H in the next row (j+1) and ith column
  }
}

# get the average H over time (average for each generation across replicates)
Hm <- rowMeans(Hs)
# compare on a graph
plot(0:gens,Hm, xlab="generation", ylab="Heterozygosity", main="N=10")
lines(0:gens, Ht, lwd=2, col="red")

```

###bonus BONUS: Go back to your stochastic simulations and graph average heterozygosity over time. How well does it match the expected decay?
**Becca needs to finish this code still**

```

# set seed to make random replicates reproducible
set.seed(4)
# set population size
N <- 100
# set starting allele frequency
p1<-0.5
# set a number of generations to simulate
gens <- 100
# set a number of replicate simulations to run
reps <- 500
colors<-rainbow(reps)
# initial population
nA2 <- round(2*N*p1)
nA1 <- 2*N-nA2
pop1 <- c(rep("A1",nA1),rep("A2", nA2))

Ht<- matrix(nrow=gens+1, ncol=reps)
dim(Ht)

# create object to store final allele frequencies
freqs1 <- numeric()
# create plot to illustrate allele frequencies over time
plot(x=NULL, y=NULL, xlim=c(0,gens),ylim=c(0,1), xlab="generation", ylab="allele frequency")

# loop through replicates:
for(i in 1:reps){
  p <- p1
  Ht[1,i]<-2*p*(1-p)
  pop <- pop1
  # loop through generations:
  for(j in 1:gens){
    newpop <- sample(pop, size=length(pop), replace=TRUE)
    newp <- sum(newpop=="A2")/length(newpop)
    Ht[(j+1),i]<-2*newp *(1-newp)
    p<-c(p, newp)
    pop<- newpop
  }
  freqs1[i] <- p[gens]
 # lines(x=0:gens, y=p, lwd=2, col=colors[i])
}
table(freqs1)
mean((freqs1))

Hm<-rowMeans(Ht)
# specify a starting gene diversity
H0 <- 0.5
# Create an object to hold the gene diversities for all generations
Ht <- matrix(ncol=3, nrow=gens+1)
Ht[1,]<- rep(H0,3)
head(Ht)

# loop through generations
for(i in 1:gens){
  Ht[i+1,] <- (1-1/(2*N))*Ht[i,]
}
# because we started with generation zero
generations <- 0:gens
# now plot

```

##Q5 What is the effective population size of a species of butterfly that usually has 1 million individuals, but once every seven years the population drops to 50 because of ENSO events?

```

N1 <- 1000000 #starting population size
N2<-50 # population after an ENSO event
t1 <- 6/7 # years before the event
t2<- 1/7 #year of the event 


Ne<-1/ ((t1/N1)+(t2/N2))
#349.895

```
Here we are going after the harmonic mean. 








