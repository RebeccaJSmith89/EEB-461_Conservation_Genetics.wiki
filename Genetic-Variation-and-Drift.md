# Drift: random genetic changes or variation within a population
The basic idea is organisms sometimes die or don't reproduce by random chance; others may produce more offspring than average, by chance. this will affect the genetic variants passed down through generations. Coined by Sewell Wright. 
### Neutrality Model
There is no positive or negative selection occurring. Any one allele is **not** more likely to be drawn than another allele. As we did in the previous lesson, we will use the neutrality model to provide a concise null hypothesis in our statistical analyses. More explicitly, the genetic change or variation from one generation to the next is due to genetic drift and neutrality, not selection. 

### Binomial distrubution: An event occurred or it did not (like flipping a coin)
So let's run some code to demonstrate drift. 
**Coin flip** 

Black or white coin flip- 5 diploid individuals (10 alleles total in population) 3 black alleles and 7 white alleles. Assuming all alleles have an equal chance to be passed onto next generation - what is the chance that the next generation will have exactly the same allele frequencies?
#how to end up with 3 black and 7 white.
```
choose(10, 3) #n = 10 and 3 is the black alleles
120 * .3^3 * .7^7 
```
That is 120 combinations, .3 chance of getting black alleles x 3 total alleles, and .7 chance of getting a white allele x 7 total alleles. Suggesting a .26 or 26% of keeping the same exact allele frequency in the subsequent generation, with the same number of individuals. Let's put this in terms of a binomial probaility : n is the total sample size (10) and k is the number of observed variants we are interested in (3), and p is the frequency of that type (.3). So in a small population, there is about a 1/4 chance that the allele frequency stays the same in the next generation. Or.. there is about **3/4 chance that it will change in the next generation**

P(k out of n) = ${n\choose k}$ $\cdot p^k(1-p)^{n-k}$


### Drift: Small population size versus large population size
The larger the population, the smaller we expect the deviation to be by chance. Genetic drift is essentially evolutionary sampling error, and devations between generations are greater in populations with smaller sample sizes. 

### Individual-based model of drift

```
set.seed (4) 
N<-10
p1<- 1/ (2*N)
gens<-100
reps<-10

#initial number of alleles in the population 
nA2 <- round(2*N*p1)
nA1 <- 2*N-nA2

pop1<- c(rep("A1", nA1), rep("A2", nA2))

#create object to store final allele frequencies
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
  lines(x=0:gens, y=p, lwd=2)
}

```
![IBM_10N](https://user-images.githubusercontent.com/111791659/210616846-8abb3ff6-871a-4461-9b59-2a36585c3975.jpeg)
![IBM_100N](https://user-images.githubusercontent.com/111791659/210616869-4410d667-ce22-424c-b2d6-5ef65a036bba.jpeg)

### Binomial Model

#binomial model
initial_p<- 0.05 #starting allele frequency of p allele 
gen<-100 #simulation will run for 100 generations
reps<- 10 #run 10 replicates of each simulation
colors<- rainbow(reps) #colors for graph
N <- 10 # set a small pop size

plot (x=NULL, y=NULL, xlim=c(1, gen), ylim=c(0,1), xlab="Generations", ylab= "Allele Frequency") #empty plot to start

#for loop: for each replicate, draw new copy numbers of allele per generation, then reset the allele frequency 'p' and use that frequency for next generation

rbinom(n=10, size=2*N, prob=.25)# n is the number of replicates (for 1 population, you want 1 replicate); size = number of alleles in population, prob = starting AF, or AF in parentsxvb 

for(i in 1:reps) {
  p<-initial_p
  for(j in 1:(gen-1) {
    a<-rbinom(n=1, size=2*N, prob=p[j]) #AF as single number
    f<- a/(2*N)
    p<- c(p,f)
    print(p) #points on a graph to build the line over x gens
  }
  lines(x=1:gen, y=p, lwd=2, col=colors[i])
}

#large
initial_p<- 0.05 #starting allele frequency of p allele 
gen<-100 #simulation will run for 100 generations
reps<- 10 #run 10 replicates of each simulation
colors<- rainbow(reps) #colors for graph
N2 <- 10 #small pop

plot (x=NULL, y=NULL, xlim=c(1, gen), ylim=c(0,1), xlab="Generations", ylab= "Allele Frequency") #empty plot to start

#for loop: for each replicate, draw new copy numbers of allele per generation, then reset the allele frequency 'p' and use that frequency for next generation

for(i in 1:reps) {
  p<-initial_p
  for(j in 1: (gen-1)) {
    a<-rbinom(n=1, size=2*N2, prob=p[j])
    f<- a/(2*N2)
    p<- c(p,f)
  }
  lines(x=1:gen, y=p, lwd=2, col=colors[i])
}

Try changing the starting allele frequency to p=.5 and p=.75, and upping the replications to 500. What do you notice about the mean allele frequency?

**There is no bias favoring one allele over the others, with drift alone**

### Quantifying variation

