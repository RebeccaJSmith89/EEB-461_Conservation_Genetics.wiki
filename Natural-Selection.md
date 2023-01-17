# Natural selection can change allele frequencies
Thus far, we have talked about neutral variation and genetic drift not showing bias towards any allele. Now we will look at how adaptations brought by natural selection, can change allele frequencies, and affect survival and reproduction of indidivuals. If alleles affect an organism's survival and reproduction, organisms carrying those alleles are more likely to pass them onto the next generation. Therefore, selection can influence allele frequencies over generations (often the changes in allele frequencies, due to different phenotypes, are said to be heritable). 

```
p<- 0.25 #starting allele frequency of p allele 
gen<-100 #simulation will run for 100 generations
N <- 1000 # population size

plot (x=NULL, y=NULL, xlim=c(1, gen), ylim=c(0,1), xlab="Generations", ylab= "Allele Frequency" col="blue") #empty plot to start

for(j in 1:(gen-1)) {
  #draw the number of allleles 
    a<-rbinom(n=1, size=2*N, prob=p[j]) 
    f<- a/(2*N) #get the allele frequency
    p<- c(p,f) #save allele frequency
    
}
lines (x=1:gen, y=p, lwd=2)

#lets add selection

p<- 0.25 #starting allele frequency of p allele 
p2<-.25
p3<-.25
p4<-.25
gen<-100 #simulation will run for 100 generations
N <- 1000 # population size

s<-.1 #selection coefficient
s2<-.25
s3<-.05
s4<--.05

plot (x=NULL, y=NULL, xlim=c(1, gen), ylim=c(0,1), xlab="Generations", ylab= "Allele Frequency") #empty plot to start

for(j in 1:(gen-1)) {
  #draw the number of allleles 
  a<-rbinom(n=1, size=2*N, prob=p[j]) 
  f<- a/(2*N) #get the allele frequency
  p<- c(p, (f*(1+s))/(f* s+1)) #save allele frequency
  a2<-rbinom(n=1, size=2*N, prob=p2[j]) 
  f2<- a2/(2*N) #get the allele frequency
  p2<- c(p2, (f2*(1+s2))/(f2* s2+1) )
  a3<-rbinom(n=1, size=2*N, prob=p3[j]) 
  f3<- a3/(2*N) #get the allele frequency
  p3<-c(p3, (f3*(1+s3))/(f3* s3+1) )
  a4<-rbinom(n=1, size=2*N, prob=p4[j]) 
  f4<- a4/(2*N) #get the allele frequency
  p4<-c(p4, (f4*(1+s4))/(f4* s4+1) )
  
}

lines(x=1:gen,y=p, lwd=2, col="blue")
lines(x=1:gen, y=p2, lwd=2, col= "green")
lines(x=1:gen, y=p3, lwd=2, col= "darkred")
lines(x=1:gen, y=p4, lwd=2, col= "cyan")
```
Now you can see how a different selection coefficient can change allele frequencies generation after generation. Can you see that alleles with a higher selection coefficient have an adavantage? 

