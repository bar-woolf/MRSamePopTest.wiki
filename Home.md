# A simple falsification test for the Two-Sample Mendelian randomisation 'same population' assumption.

## Background 
This package runs a simple falsification test for the 'same population' assumption made by 2SMR. In order for 2SMR estimates to be meaningful, effects must be drawn from the same population. Intuitively, if this were true, then there would only be chance differences between effect estimates for the same phenotype from the two studies. Hence, if data on the exposure and/or outcome (or a different phenotype) is available from both the exposure and outcome samples we can test the 'same population' assumption by testing if the average difference in SNP effects is zero. The test runs a fixed and/or random effects meta-analysis of the difference in the SNP-phenotype effect estimates between the outcome and exposure. For more information please see the preprint (https://doi.org/10.31219/osf.io/gvt87).  n.b. this package requires the installation of the 'meta' package.

### Things to think about when applying the test

Binary phenotypes from a BOLT-LMM are on the risk difference scale, while those from PLINK are on the OR scale. IF you want to use this method in such an instance you will need to convert between the two (see https://doi.org/10.5523/bris.pnoat8cxo0u52p6ynfaekeigi for more details).

Under the null hypothesis, all differences are homogeneous. We would therefore generally suggest implementing the test using a fixed effects meta-analysis. 

The current test assumes that SNPs are not in LD with each other. Please email me if you would be interested in having a version which can account for correlated variants. 

Because of imprecision in SNP effect estimates, this test is likely to be underpowered when MR/GWASs would be underpowered. 

Winner's Curse could bias our test anti-conservatively in studies that do not address it with a replication sample or statistical correction.

Different amounts of residual confounding or selection bias in the GWAS estimates, and lack of harmonisation, could bias the test.

## Citation 
Woolf, B., Sallis, H., Munafo, M. R., & Gill, D. (2022, June 21). MRSamePopTest: Introducing a simple falsification test for the Two-Sample Mendelian randomisation ‘same population’ assumption. https://doi.org/10.31219/osf.io/gvt87

## Installation  

install.packages("RecordTest")

install.packages("meta")

install.packages("devtools")

devtools::install_github('bar-woolf/MRSamePopTest')

?MRSamePopTest::same_pop_test

## Usage

same_pop_test(
  Bexp,
  Bout,
  SEexp,
  SEout,
  SNPlist,
  Random = T,
  Fixed = T,
  Fisher = F,
  sm = "md"
)

### Arguments
Bexp: SNP-phenotype associations for the exposure sample.

Bout: SNP-phenotype associations for the outcome sample.

SEexp: Standard error of the SNP-phenotype associations for the exposure sample.

SEout: Standard error of the SNP-phenotype associations for the outcome sample.

SNPlist: list of rsid's for the SNPs used.

Random: Logical indicating if a random effects meta-analysis should run, defult = T.

Fixed: Logical indicating if a fiexed effects meta-analysis should run, defult = T.

Fisher: If to use Fisher's method or IVW to cobine estimates, defult = F.

sm: A character string indicating underlying summary measure, e.g., "RD", "RR", "OR", "ASD", "HR", "MD", "SMD", or "ROM".

## Example

library(TwoSampleMR)

#extracting list of SNPs used as instruments

exp <- extract_instruments(outcomes="ieu-b-4760")

#extracting data on outcome from outcome sample

out<- extract_outcome_data( exp$SNP,  c("ieu-a-1009"))

#harmonising expousre and outcome data 

dat <- harmonise_data(exp, out, action = 2)

#extracting data on outcome from exposure sample

ukb_out<-extract_outcome_data(dat$SNP,"ukb-b-4062")

#combining data for analysis

ukb_out$beta.ukb<-ukb_out$beta.outcome

ukb_out$se.ukb<-ukb_out$se.outcome

ukb_out<-ukb_out[,c("SNP","beta.ukb","se.ukb","effect_allele.outcome")]

snp_comp<-merge(dat[,c("SNP","beta.outcome","effect_allele.exposure","se.outcome")],ukb_out, by="SNP")

#running analysis

same_pop_test(SNPlist=snp_comp$SNP, Bexp=snp_comp$beta.ukb, Bout=snp_comp$beta.outcome, SEexp=snp_comp$se.ukb, SEout=snp_comp$se.outcome, Random=T, Fixed=F)

#example taken from (https://doi.org/10.31219/osf.io/gvt87)

## Source code 

same_pop_test <- function(Bexp, Bout, SEexp, SEout, SNPlist, Fisher=F, Random=T, Fixed=T,sm="md"){
  Bout<-Bout*sign(Bexp)
  Bexp<-abs(Bexp)
  diff<-Bexp-Bout
  sediff<-(SEexp^2+SEout^2)^0.5
  if(Fisher==T){
    p.diff<-2*pnorm(abs((diff)/sediff),low=F)
    return(RecordTest::fisher.method(p.diff))
  }
  if(Fisher==F){
    meta::forest(meta.comp <- meta::metagen(TE=diff, seTE=sediff ,   test.subgroup=F, studlab = SNPlist, fixed = Fixed, random=Random,  sm=sm, tau.common = FALSE),  leftcols = c("studlab","effect.ci") ,leftlabs=c("SNP","Difference [95% CI]"), smlab="", rightcols =F)
    return(meta.comp) }}

## Contact 

If you want more information, you can email me at benjamin.woolf@bristol.ac.uk