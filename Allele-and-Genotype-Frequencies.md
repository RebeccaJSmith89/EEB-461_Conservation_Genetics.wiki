# Introduction to population genetics
### Much of pop gen concerns itself with establishing expectations for genetic variants or alleles, in a population. If we have underlying expectations for how alleles should behave under simple assumptions, we can test those assumptions, by looking for deviations for our expecations.

### As always, start by setting your working directory in R studio. And library in the popgenr package 
`` library ("popgenr") ``

Let's establish a few definitions. An **allele** is a genetic variant. We will talk about alleles usually as Single Nucleotide Polymorphisms (SNPs), where there is just a one base pair is changed. For example, the DNA sequence GTAG[C]TAGAC is changed to GTAG[T]TAGAC. The base in brackets is polymorphic, and at that site, the sequence either contains the C base or the T base. Alleles have **frequencies** in populations. How often do we see the [T] allele or the [C] allele in the population. We can multiply the allele frequencies to get **genotype** frequencies in a population. We will also assume organism are diploid in our exercises, so each organism will have two copies of their genome, and two alleles at a single locus. In our example above, an organims could be **homozygote **for T or C: CC or TT, or **heterzygote** CT. Three possible genotypes in total. 

### Allele Frequencies
The T allele will be at some frequency, _p_ in the population, a _p_ can be a value from 0 to 1. If we randomly draw an individual from the population, what is the probability that individual will have the T allele at this polymorphic locus? The probability of drawing at T allele is equal to its frequency _p_. To calculate the homozygote genotype frequency of _p_ we square it, p x p = p2. Let's set this up in R. 

Start by giving the allele frequency
`` p <- 0.5`` 
and the homozygote genotype frequency 
``p^2``



