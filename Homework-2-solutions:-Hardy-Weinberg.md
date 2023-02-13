# Week 2 (Ch 5: Hardy-Weinberg and friends)

### Question 1: What are the Hardy-Weinberg genotype proportions for a locus with three alleles? (hint: use p1, p2, and p3 to represent the three allele frequencies)

Remember, genotype proportions- so we need 2 alleles (assuming our organism is diploid). Genotypes are: 
p1xp1
p1xp2 or p2xp1
p1xp3 or p3xp1
p2xp2
p2xp3 or p3xp2
p3xp3

### Question2. What are the Hardy-Weinberg genotype proportions for a locus with any arbitrary number of alleles?

We have K alleles and our Genotypes are: 

K homozygotes and $K^2$ - K heterzygotes. Put them together.. $K +  \frac{K^2 - K}{2} = \frac{K^2 +K}{2}$

or

... Lets call alleles $A_i$ and $A_j$.

$A_i$ x $A_i$ for homozygotes (or $A_i^2$)  and 
2x $A_i$ x $A_j$ for heterzygotes (or 2 $A_i$ $A_j$). 

### Question3. Use the random union of gametes model to show that it takes one extra generation to establish HWE when males and females initially have different allele frequencies.

Without the algebra.. intuitively think about this. We will start in Gen 0, with different female and male allele ratios. Our offspring genotypes from Gen 0 to Gen 1 will be 

P= freq(AA)= $p_f$ x $p_m$

2Q= freq (Aa)= $p_f q_m$ + $p_m q_f$

R= freq (aa) = $q_f x q_m$ 

Now assume that our Gen 1 created equal ratios of male and female **offspring** . So we now have a 50% chance to pull at p allele from a female and a p allele from a a male. Our Gen 2 gametes will now be in HWE. 

Question 3Bonus: Sex linked: 

### Question 4. For each locus, test the null hypothesis of Hardy-Weinberg proportions (from tiger salamander data). I reused the same code and changed the observed genotype numbers at each locus. 

```
#Locus Dlx3	
N<-51 #population size
CCob<- 12	
CMob<-28	
MMob<-11
#now calculate the C allele frequency from the observed genotypes

Cfreq<- (CCob + (CMob/2))/ N  #.51
Mfreq <- 1 - Cfreq #.49

#Now multiply the allele frequencies by N to get expected counts of individuals with each genotype

CCex<-N* (Cfreq)^2 #13
CMex <- N* 2* (Cfreq * Mfreq) #26
MMex<- N* (Mfreq)^2 #12

#now chisq test to get a p value
chi2<-(CCex-CCob)^2/CCex +(CMex-CMob)^2/CMex +(MMex-MMob)^2/MMob

pvalue <- pchisq (chi2, df=1, lower.tail=FALSE)
c(stat=chi2, pvalue=pvalue)
## fail to reject null hypothsis; at this loci, population is in HWE

```

```

#Locus Gnat1
N<-51 #population size
CCob<- 18	
CMob<-18	
MMob<-15
#now calculate the C allele frequency from the observed genotypes

Cfreq<- (CCob + (CMob/2))/ N  #.53
Mfreq <- 1 - Cfreq #.47

#Now multiply the allele frequencies by N to get expected counts of individuals with each genotype

CCex<-N* (Cfreq)^2 #14
CMex <- N* 2* (Cfreq * Mfreq) #26
MMex<- N* (Mfreq)^2 #11

#now chisq test to get a p value
chi2<-(CCex-CCob)^2/CCex +(CMex-CMob)^2/CMex +(MMex-MMob)^2/MMob

pvalue <- pchisq (chi2, df=1, lower.tail=FALSE)
c(stat=chi2, pvalue=pvalue)
#pvalue = .04; reject the null; at this locus, population is NOT in HWE

```
```

#Locus Gnat2
N<-51 #population size
CCob<- 6	
CMob<-23	
MMob<-22
#now calculate the C allele frequency from the observed genotypes

Cfreq<- (CCob + (CMob/2))/ N  #.35
Mfreq <- 1 - Cfreq #.65

#Now multiply the allele frequencies by N to get expected counts of individuals with each genotype

CCex<-N* (Cfreq)^2 #6
CMex <- N* 2* (Cfreq * Mfreq) #23
MMex<- N* (Mfreq)^2 #22

#now chisq test to get a p value
chi2<-(CCex-CCob)^2/CCex +(CMex-CMob)^2/CMex +(MMex-MMob)^2/MMob

pvalue <- pchisq (chi2, df=1, lower.tail=FALSE)
c(stat=chi2, pvalue=pvalue)
#pvalue= .9, fail to reject the null; this population is in HWE at this locus

```

### Question 5. Suggest a hypothesis to explain the results of your HW tests. Keep in mind that the data consist of three loci from the exact same sample of individuals.

We want to think about what would cause a deviation from HW in just 1 loci and not the other 2, in the **same exact population**? In order for a population to be in HWE at a locus, the HW assumptions need to be met. Remember, those are... no mutation, no migration, no natural selection. In class we talked about how mutations have little effect on the populations, and are lost almost as fast as the entered the population. Next is migration, we which would be new individuals entering the popualation. We know this isn't the case here, because we have the same population number at each locus. Therefore, we are left with Natural Selection. Natural selection has the power to affect a single loci. Additionally, Mutation, Migration, and non random mating (assortative mating) would affect all loci in individuals, not just a single locus.
