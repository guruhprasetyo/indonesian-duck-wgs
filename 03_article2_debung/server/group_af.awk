# Per-population allele counts from 'bcftools query -f "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n"' output.
# -v GRP=grp16.txt (sample<TAB>population), -v SAMPLES=samples.txt (order of query columns), -v MODE=markers|all
# MODE=markers keeps SNPs with Debung called in >= 8 alleles, the other 77 birds in >= 108 alleles and |AF_Debung - AF_rest| >= 0.8.
BEGIN{FS=OFS="\t"
  while((getline l < GRP)>0){split(l,a,"\t"); g[a[1]]=a[2]; if(!(a[2] in seen)){seen[a[2]]=1; P[++np]=a[2]}}
  n=0; while((getline s < SAMPLES)>0){n++; col[n]=(s in g)?g[s]:""}
  printf "CHROM\tPOS\tREF\tALT\tAF_DEBUNG\tAF_REST\tAN_DEBUNG\tAN_REST"; for(i=1;i<=np;i++) if(P[i]!="DEBUNG") printf "\tAF_%s",P[i]; print ""}
{ delete ac; delete an
  for(j=1;j<=n;j++){p=col[j]; if(p=="") continue; x=$(j+4)
    for(k=1;k<=length(x);k++){c=substr(x,k,1); if(c=="0"||c=="1"){an[p]++; if(c=="1") ac[p]++}}}
  rA=0; rN=0; for(i=1;i<=np;i++) if(P[i]!="DEBUNG"){rA+=ac[P[i]]; rN+=an[P[i]]}
  dN=an["DEBUNG"]+0; dA=ac["DEBUNG"]+0
  fD=(dN>0)?dA/dN:-1; fR=(rN>0)?rA/rN:-1
  if(MODE=="markers"){ if(dN<8||rN<108) next; d=fD-fR; if(d<0) d=-d; if(d<0.8) next }
  printf "%s\t%s\t%s\t%s\t%.3f\t%.3f\t%d\t%d",$1,$2,$3,$4,fD,fR,dN,rN
  for(i=1;i<=np;i++){q=P[i]; if(q=="DEBUNG") continue; printf "\t%s",(an[q]>0)?sprintf("%.3f",ac[q]/an[q]):"NA"}; print ""}
