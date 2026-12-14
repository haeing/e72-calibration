#!/bin/bash
# Per-run BLC timing pass: K18Tracking (dump bin built from UserK18Tracking-dump.cc) for MAXSEC seconds on the run's conf with
# DCTDC replaced (env DCTDC, default the period structure file; env DCDRFT optional), then K-only per-wire offsets (xt_wire.C)
# -> $OUT/runNNNNN/k-blc{1,2}.txt, btof.txt. KEEP=1 keeps k18.root. Macros are compiled in $MACRO (a copy, not this repo).
# args: run period(2025nov|2026apr|2026nov)
r=$1; p=$2; rr=$(printf %05d $r)
X=/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/blc; P=/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/param-e72
A=/gpfs/group/had/sks/Users/haein/work/e72/ana/e72; BIN=/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/k18-ms/build/K18Tracking
D=/ghi/fs02/orig_root_fs02/had/sks/E72/JPARC2025Nov/e72_2025nov; MAXSEC=${MAXSEC:-1200}
W=${OUT:-$X/perrun}/run$rr; mkdir -p $W
sed -e "s#^DCTDC:.*#DCTDC:\t${DCTDC:-$X/dctdc/DCTdcParam_e72_$p.kstruct}#" ${DCDRFT:+-e "s#^DCDRFT:.*#DCDRFT:\t$DCDRFT#"} $P/conf/default/analyzer_e72_run$rr.conf > $W/analyzer.conf
cd $A && timeout -s INT $MAXSEC $BIN $W/analyzer.conf $D/run$rr.dat $W/k18.root > $W/k18.log 2>&1
G=$(awk '/^DCGEO:/{print $2}' $W/analyzer.conf); XT=$(awk '/^DCDRFT:/{print $2}' $W/analyzer.conf)
win=$(root -l -b -q -e 'TFile f("'$W/k18.root'"); auto t=(TTree*)f.Get("k18"); t->Draw("btof0>>h(400,-8,8)","ntK18>0","goff"); TH1*h=(TH1*)gDirectory->Get("h"); double pp=h->GetBinCenter(h->GetMaximumBin()); h->GetXaxis()->SetRangeUser(pp+2,8); double kk=h->GetBinCenter(h->GetMaximumBin()); double nk=h->Integral(h->FindBin(kk-0.6),h->FindBin(kk+0.6)); printf("WIN %.3f %.3f %.0f %lld\n",pp,kk,nk,t->GetEntries("ntK18>0"));' 2>/dev/null | grep WIN)
echo "$r $p $win" > $W/btof.txt
set -- $win; kk=$3
cd ${MACRO:-$X/macro}
for d in BLC1 BLC2; do root -l -b -q "xt_wire.C+(\"$W/k18.root\",\"$G\",\"$XT\",\"$d\",\"$W/k-$(echo $d | tr A-Z a-z)\",15,70,$(echo "$kk-0.6" | bc),$(echo "$kk+0.6" | bc),20)" > $W/xtw-$d.log 2>&1; done
[ -n "$KEEP" ] || rm -f $W/k18.root
echo DONE >> $W/btof.txt
