# Statistical Tests $\chi^2$ 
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
**becca notes $\sum$ and $\frac{1}{2}$ 

display equation
 $$
\frac{1}{2}
$$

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

## Real Data
Now let's read in a real microsatellite data set. To start with, the number of loci, alleles at each loci, observed/expected frequencies are all unknown. We can figure it all out with some commands in R. And then once we have our observed/expected genotype frequencies, we can use the Chi-square test to give us a p-value. 

``data(genotypes)``

``str(genotypes)`` #command that tells us about the data set 

#we have a data frame, with 181 rows, and 20 columns. the first two columns are the individual $ID and the $population they came from. Each individual then has genotypes at each locus. Let's figure out how many loci there are in this data set.
```
rownames(genotypes)<- genotypes$ID
genotype<-genotypes[,-c(1,2)] #lets get rid of the $ID and $pop columns
num.loci<-length(genotype)/2
```

##this dataset has two columns for each individual representing the two copies of one locus in a sampled diploid pine tree. The length() function gave us the totoal number of columns, so we divided by two, since each individual has exactly two alleles for each locus. Here we have 9 loci sampled from 181 individual pine trees. 

##Each individual has 2 alleles / locus, however, the population can have 2+ alleles/ locus. let's cound the number of allelels at each locus. We'll do this with a for loop. First we need to create empty variables, so that each output of the loop can be saved.

```
hom_exp<-NULL
hom_obs<-NULL
het_exp<-NULL
het_obs<-NULL
```


##below is the input for the forloop; anything we input after the { will be performed for all the values in the vecotr we specified (from 1 to total number of loci (9)).We will collect each locus as a combination of 2 columns; and we'll do this by specifiying the odd number colums, and assign the data to an object, that that every odd number column, plus the one immediately next to it is collected. We'll leave the row blank, so that we will pull all rows in that column.

```
for(n in 1: (num.loci)){
  current <-n*2-1
  locus<-c(genotype[,current], genotype [, current +1])
  alleles<-unique(locus)
  alleles<-alleles[alleles!=-1]
  p_allele<-NULL
  for(a in 1: length(alleles)){
    p_allele<-c(p_allele, 
                sum(alleles[a] == locus)/sum(locus!= -1))
  }
  hom_exp<-c(hom_exp, sum(sapply(p_allele, function(x)x^2)))
  obs<-0
  for(i in 1: length(genotype[,current])){
    if(genotype[i,current]!=-1){
      if(genotype[i, current]==
         genotype[i,current+1]){
        obs<-obs+1
      }
    }
  }
  hom_obs<- c(hom_obs, obs/(sum(locus!=-1)/2))
}

#to get het obs and het exp just subtract from hom_obs and hom_exp

het_exp<-1- hom_exp
het_obs<- 1- hom_obs

```

#plot
```
plot(het_obs,het_exp)
abline( lm(het_exp~ het_obs))
reg<-summary(lm(het_exp~het_obs))
rr<- reg$r.squared
rrlabel<-paste("r-squared =" , round(rr, digits = 3))
pv<-reg$coefficients[2,4]
pvlabel<-paste("P-value =" , pv)
text(0.6, 0.2, rrlabel)
text (0.6, 0.14, pvlabel)

```

