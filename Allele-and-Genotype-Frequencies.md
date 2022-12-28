## Introduction to population genetics
Much of pop gen concerns itself with establishing expectations for genetic variants or alleles, in a population. If we have underlying expectations for how alleles should behave under simple assumptions, we can test those assumptions, by looking for deviations for our expecations.

As always, start by **setting your working directory** in R studio. And library in the popgenr package 
`` library ("popgenr") ``

Let's establish a few definitions. An **allele** is a genetic variant. We will talk about alleles usually as Single Nucleotide Polymorphisms (SNPs), where there is just a one base pair is changed. For example, the DNA sequence GTAG[C]TAGAC is changed to GTAG[T]TAGAC. The base in brackets is polymorphic, and at that site, the sequence either contains the C base or the T base. Alleles have **frequencies** in populations. How often do we see the [T] allele or the [C] allele in the population. We can multiply the allele frequencies to get **genotype** frequencies in a population. We will also assume organism are diploid in our exercises, so each organism will have two copies of their genome, and two alleles at a single locus. In our example above, an organims could be **homozygote** for T or C: CC or TT, or **heterzygote** CT. Three possible genotypes in total. 

**Becca add HW definitons**

## Allele and Genotype Frequencies
The T allele will be at some frequency, _p_ in the population, a _p_ can be a value from 0 to 1. If we randomly draw an individual from the population, what is the probability that individual will have the T allele at this polymorphic locus? The probability of drawing at T allele is equal to its frequency _p_. To calculate the homozygote genotype frequency of _p_ we square it, p x p = p2. Let's set this up in R. 

Start by giving the allele frequency
`` p <- 0.5`` 
and the homozygote genotype frequency 
``p^2``

What about the heterzyogote genotype frequencies? According to Hardy-Weinburg principle, if the homozygote exists as p^2, then heterozygotes exist in a population with a frequency of 2p(1-p), where 1-p = q. 

We can observe the expected genoytpe frequencies over a range of possible allele frequencies by plotting their relationship. 
``curve (x^2, 0, 1) ``

The above curve fxn generated an image with a smooth line representing the relationship between x (x-axis) and x^2 (y-axis).
Now we can make the graph a little fancier and add labels and colors. yay. 


```
curve (x^2, 0, 1, xlab= "Allele Frequencies", ylab= "Genotype Frequencies", col = "green", lwd=2)
text (0.6, 0.2, "homozygotes", col= "green")
``` 
 **How can you interpret this graph?** **What about heterozygote frequencies?**

```
curve (2*x* (1-x), 0, 1, add=TRUE, xlab = "Allele Frequences", ylab = "Genotype Frequencies", col= "blue", lwd =2)
text (0.25, 0.5, "heterozygotes", col= "blue")
```
**Discuss what you are seeing on your graph, in terms of allele and genotype frequencies**. **What is happening when the lines intersect on the graph?**

Let's put a point on the graph where the lines intersect. To do so, we need to set the equations for heterzygotes and homozygotes equal to eachother. 

p^2= 2p(1-p) #expand the equation

p^2=2p- 2p^2 #then simplify

p = 2 - 2p #which gives

p = 2/3

```
p <-2/3 
all.equal (p^2, 2*p*(1-p))
points (p, p^2, lwd=2, cex=2) #add circle to graph at intersecting point
```
## Simulating Genotypes
Now let's simulate allele frequencies and genotype frequencies. We'll mave a vector with the alleles in the population, and a vector with individuals in the population. Then we can create a matrix that includes all of our indidivudals in the populatin, each with two alleles (because they are diploids). 
we will create individual genotypes using a for loop to randomly choose alleles in our population.

```
allele <- c(rep("A", 2), rep("a",8))
print (allele) #to see what is in your allele object
popsize<- 100
pop <-matrix(nrow=popsize, ncol=2) #matrices are read row, column

for(i in 1:popsize) {
  pop [i,1]<- sample(allele, 1)
  pop [i,2]<- sample(allele, 1)

}
```
Ok, so now you have a population with 100 individuals, each with two alleles, (either A, or a), giving them a heterzygote or homozygote genotype. Now, lets calculate the allele frequencies of the A allele and the a allele. 

```
Acount<- 0
for (i in 1: popsize) {
  if(pop[i, 1]=="A") {
    Acount <- Acount+1
    
  }
  if (pop [i,2] == "A"){
    Acount<- Acount +1
  }
}
Afreq<- Acount/ (popsize*2)
```
Everyone's will be slightly different, but close to .2, because of the randomness from the first forloop. You can set up another forloop to count the a allele

```
acount<- 0
for (i in 1: popsize) {
  if(pop[i, 1]=="a") {
    acount <- acount+1
    
  }
  if (pop [i,2] == "a"){
    acount<- acount +1
  }
}
afreq<- acount/ (popsize*2)
```
**What is the allele frequency of the "a" allele?** **What is another way to write that? Hint: think in HW terms**

Now let's count genotype frequencies? **What are the three possible genotypes at this locus?**

```
Hcount<- 0
AAcount <-0
for (i in 1:popsize) {
  if(pop [i,1] == "A"){
    if (pop[i,2]== "a"){
      Hcount<- Hcount+1
    }else{
        AAcount<- AAcount+1
      }
  }
  if (pop[i,1]=="a"){
    if(pop[i,2]=="A"){
      Hcount <- Hcount+1
    }
  }
}
Hcount
Hetfreq<-Hcount/(popsize)
AAfreq<- AAcount/ (popsize)
```
**We have the AA, and the Aa frequency, how can we find the aa homozygote without making another loop?**

Now let's plot this. We will make our 3 simulated/ "observed" points, with X,Y coordinates, where the X coordinate is going to the the A allele frequency (calculated above =0.2ish) and the Y coordinate is one of the genotype frequencies. Then we will add our expected range, which is the HWP.

```
plot(Afreq, Hetfreq, xlab = "Allele Frequency", ylab= "Genotype Frequency", ylim= c(0,1), xlim=c(0,1), col="blue") 

par(new=TRUE) #use this line to keep preceding plot, so multiple plots can be adde

plot(Afreq, AAfreq, xlab= " ", ylab= " ", ylim=c(0,1), xlim=c(0,1), col="green")

par(new=TRUE)

plot(Afreq, aafreq, xlab= " ", ylab= " ", ylim=c(0,1), xlim=c(0,1),col="red") 

curve(2*x* (1-x), 0, 1, add=TRUE, ylab=NULL, lwd=2, ylim=c(0,1), col="darkblue")

curve(x**2, 0, 1, add=TRUE, ylab=NULL, lwd=2, ylim=c(0,1), col="darkgreen")

curve((1-x)**2, 0, 1, add=TRUE, ylab=NULL, lwd=2, ylim=c(0,1), col="darkred")

text(0.5, 0.7, "Aa", col ="blue")
text(0.9, 0.7, "AA", col ="green")
text(0.1, 0.7, "Aa", col ="red")

```

**Do our observed and expected points match or are have our observed points deviated from the expected frequency ranges?**
Try recreating Allele and Genotype frequencieds with 1000 replicates. 

## Calculate Allele frequencies from real data

```
curve(x^2, 0,1, xlab= "Allele Frequencies", ylab= "Genotype Frequencies", col= "green", lwd=2)
text(0.6, 02, "Homozygote", col="green")
curve(2*x*(1-x), 0,1, add=TRUE, xlab= "Allele Frequencies", ylab="Genotype Frequencies", col="blue", lwd=2)
text(0.25, 0.5, "Heterzygotes" col="blue")
points(snp$p, snp$hom, pch=19, col="green") #pch is "plotting character" and gives a solid, filled in point.
points(snp$p, snp$het, pch =19, col="blue")
```

**Do the observed points agree with the distribution of expected data?** 

