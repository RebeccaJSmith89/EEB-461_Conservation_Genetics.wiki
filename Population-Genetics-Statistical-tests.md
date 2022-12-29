# Statistical Tests
Now we know about Hardy-Weinberg assumptions, and how to calcute allele and genotype frequency expectations, and compare to our observed data. The next step is to use the Chi-squared statistical test and explore if our observed genotype frequencies are deviating from our expecations based on Hardy-Weinberg predictions. However, the chi-squared test is a comparison between **observed and expected numbers, not frequencies.** So we must calculate expected frequencies, and then multiply by the population size, to get an expected number of individuals, in the population, with those genotype frequencies.

## Chi-squared test calcuations
Let's use a real dataset, of 2 alleles, genotype counts from 501 people in Lagos, Nigeria (Taiwo et al. 2011); Genoytypes are hemoglobin-producing gene.
Also, the chi-squred test is a hypothesis test; we will be calculating and interpreting a p-value. **What is the null hypothesis?**

When we are thinking about genotype frequencies and testing HW, our null hypotheis is **HW**. Explicitly: The observed genotypes are in HW proportion.

#observed genotype frequencies
```
AA<-366
AS<-123
SS<-12
n<-501
```
#calculate S allele frequency

```
p<-(SS +(AS/2))/n #why do you divide AS by 2? 
q<- 1-p

```

#now calculate the expected genotype frequences

```
EAA<-n*(q^2) 
EAS<-n*(2*p*q)
ESS<-n *(p^2)
expegf<- c(EAA, EAS, ESS)
obsgf<- c(AA, AS, SS) #keep in same order for next line to work 
```

#now calculate chi-sq
```
chi2<- sum((expegf-obsgf)^2/expegf)
```

#use built in fxn chi-sq test to get a p-value and determine whether number of genotypes observed matches expected 

```
pvalue<-pchisq(chi2, df=1, lower.tail=FALSE)
```
