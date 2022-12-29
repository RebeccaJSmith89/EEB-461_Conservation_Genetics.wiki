# Statistical Tests
Now we know about Hardy-Weinberg assumptions, and how to calcute allele and genotype frequency expectations, and compare to our observed data. The next step is to use the Chi-squared statistical test and explore if our observed genotype frequencies are deviating from our expecations based on Hardy-Weinberg predictions. However, the chi-squared test is a comparison between **observed and expected numbers, not frequencies.** So we must calculate expected frequencies, and then multiply by the population size, to get an expected number of individuals, in the population, with those genotype frequencies.

## Chi-squared test calcuations
Let's use a real dataset, of 2 alleles, genotype counts from 501 people in Lagos, Nigeria (Taiwo et al. 2011); Genoytypes are hemoglobin-producing gene.
Also, the chi-squred test is a hypothesis test; we will be calculating and interpreting a p-value. **What is the null hypothesis?**

When we are thinking about genotype frequencies and testing HW, our null hypotheis is **HW**. Explicitly: The observed genotypes are in HW proportion.

observed genotype frequencies
```
AA<-366
AS<-123
SS<-12
n<-501
```
calculate S allele frequency

```
p<-(SS +(AS/2))/n #why do you divide AS by 2? 
q<- 1-p

```

now calculate the expected genotype frequences

```
EAA<-n*(q^2) 
EAS<-n*(2*p*q)
ESS<-n *(p^2)
expegf<- c(EAA, EAS, ESS)
obsgf<- c(AA, AS, SS) #keep in same order for next line to work 
```

now calculate chi-sq
```
chi2<- sum((expegf-obsgf)^2/expegf)
```

use built in fxn chi-sq test to get a p-value and determine whether number of genotypes observed matches expected 

```
pvalue<-pchisq(chi2, df=1, lower.tail=FALSE)
```
Now, interpret your p-value. Do you reject the null or fail to reject the null?

## Larger departures from HW
Remember, if we do not detect any deviations from HW this does not imply random mating, or that selection is not present, bc HW is robust to many violations. Let's now look at a dataset with a larger departure from HW using Daphnia pulex (Paland et al. 2005)

```
AA<-34
AS<-100
SS<-00
n<- AA+ AS + SS
```

Now, you calculate the expected genotype frequencies, and the resulting p-value. 

## Plot data
```
dat<-matrix(c(obsgf,expegf), nrow=2, byrow=T)
barplot(dat, beside=T,
        col=c("turquoise4", "sienna1"),
        names.arg=c("AA", "SA", "SS"))
legend(x="topright", legend=c("Observed", "Expected"),
       pch=15, col=c("turquoise4", "sienna1"))
```

## More than 2 alleles at one locus
So far, we've been thinking about loci where there are only two alleles in the population at a specific locus. However, that is not always the case. Let's look at a locus with three alleles: p1, p2, p3

```
p1<-0.2
p2<- 0.3
p3<-0.5
```
Now find p^2, the genotype frequency of each homozyogote. In R, we can use the sapply function, to square all three at once. 

`` sapply(c(p1, p2, p3) function(x) x^2)``

To get the overall homozyogote genotype frequency: 
`` sum(sapply(c(p1, p2, p3), function(x) x^2))``


