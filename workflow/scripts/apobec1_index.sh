#!/usr/bin/env bash
# Per-library APOBEC1 (C-to-U) editing measures, independent of somatic calls.
#
#   1. Known sites: reads at each known C-to-U site (BED6, strand = edited
#      transcript's strand): depth, reference-base reads, edited reads
#      (C>T on +, G>A on -) and any other base.
#   2. 3' UTR index: over callable 3' UTR bases, sense-strand C-to-U
#      mismatches per sense C read (the C-to-U counterpart of the A-to-I
#      editing index), with sense G-to-A as the noise baseline. 3' UTRs on
#      both strands are left out (sense unknown).
#   3. Apobec1 expression: fragments (read names) with MAPQ >= min_mapq
#      overlapping the gene's exons, plus uniquely mapped fragments from the
#      STAR logs as the library size.
#
# Counts only; apobec1_summary.R turns them into fractions and CPM.
#
# usage: apobec1_index.sh SAMPLE BAM FA SITES UTR3 CALLABLE EXONS MIN_MAPQ \
#            TMPDIR OUT_SITES OUT_INDEX "MPILEUP_OPTS" STAR_LOG...
set -euo pipefail
sample=$1; bam=$2; fa=$3; sites=$4; utr3=$5; callable=$6; exons=$7; mapq=$8
tmp=$9; out_sites=${10}; out_index=${11}; mp=${12}; shift 12
star_logs=("$@")
mkdir -p "$tmp"
trap 'rm -rf "$tmp"' EXIT

# --- 1. known sites -------------------------------------------------------
printf 'sample\tchrom\tpos\tstrand\tname\tref_base\tref_ok\tdepth\tref_reads\tedited\tother\n' > "$out_sites"
if [ -s "$sites" ]; then
    sort -k1,1 -k2,2n "$sites" > "$tmp/sites.bed"
    bcftools mpileup -f "$fa" -R "$tmp/sites.bed" $mp -Ou "$bam" \
      | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%AD]\n' > "$tmp/sites.pile"
    # every site gets a row, with zeros where no read covers it
    awk -v s="$sample" 'BEGIN{FS=OFS="\t"}
        FNR==NR { n++; ch[n]=$1; ps[n]=$3; nm[n]=$4; st[n]=$6; next }
        { k=$1":"$2; seen[k]=1; R[k]=toupper($3); ALT[k]=$4; AD[k]=$5 }
        END { for(i=1;i<=n;i++){ k=ch[i]":"ps[i]
                if (!(k in seen)) { print s, ch[i], ps[i], st[i], nm[i], "NA", "NA", 0, 0, 0, 0; continue }
                na=split(ALT[k],al,","); split(AD[k],ad,",")
                dp=ad[1]; for(j=1;j<=na;j++) dp+=ad[j+1]
                want = (st[i]=="-") ? "G" : "C"; edit = (st[i]=="-") ? "A" : "T"
                ok = (R[k]==want); rr = ok ? ad[1] : 0; ed = 0
                if (ok) for(j=1;j<=na;j++) if (toupper(al[j])==edit) ed=ad[j+1]
                print s, ch[i], ps[i], st[i], nm[i], R[k], ok, dp, rr, ed, dp-rr-ed } }' \
        "$tmp/sites.bed" "$tmp/sites.pile" >> "$out_sites"
fi

# --- 2. 3' UTR C-to-U index ----------------------------------------------
utr_pile() {  # $1 = + or -, region BED on stdin is in $tmp/utr$1.bed
    local st=$1 f="$tmp/utr${1}.bed"
    if [ ! -s "$f" ]; then echo "0 0 0 0"; return; fi
    bcftools mpileup -f "$fa" -R "$f" $mp -Ou "$bam" \
      | bcftools query -f '%REF\t%ALT\t[%AD]\n' \
      | awk -v st="$st" '
          BEGIN { if (st=="+") { c="C"; u="T"; g="G"; a="A" } else { c="G"; u="A"; g="C"; a="T" } }
          { r=toupper($1); if (r!=c && r!=g) next
            na=split($2,al,","); split($3,ad,","); dp=ad[1]; for(i=1;i<=na;i++) dp+=ad[i+1]
            for(i=1;i<=na;i++) { x=toupper(al[i])
              if (r==c && x==u) cu+=ad[i+1]; else if (r==g && x==a) ga+=ad[i+1] }
            if (r==c) ccov+=dp; else gcov+=dp }
          END { print ccov+0, cu+0, gcov+0, ga+0 }'
}
if [ -s "$utr3" ] && [ -s "$callable" ]; then
    awk 'BEGIN{FS=OFS="\t"} $6=="+"' "$utr3" | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge > "$tmp/p.bed"
    awk 'BEGIN{FS=OFS="\t"} $6=="-"' "$utr3" | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge > "$tmp/m.bed"
    cut -f1-3 "$callable" | sort -k1,1 -k2,2n | bedtools merge > "$tmp/c.bed"
    bedtools subtract -a "$tmp/p.bed" -b "$tmp/m.bed" | bedtools intersect -a - -b "$tmp/c.bed" > "$tmp/utr+.bed"
    bedtools subtract -a "$tmp/m.bed" -b "$tmp/p.bed" | bedtools intersect -a - -b "$tmp/c.bed" > "$tmp/utr-.bed"
    read pc pcu pg pga < <(utr_pile +)
    read mc mcu mg mga < <(utr_pile -)
    utr_bp=$(cat "$tmp/utr+.bed" "$tmp/utr-.bed" | awk '{s+=$3-$2} END{print s+0}')
else
    pc=0; pcu=0; pg=0; pga=0; mc=0; mcu=0; mg=0; mga=0; utr_bp=0
fi

# --- 3. Apobec1 expression ------------------------------------------------
if [ -s "$exons" ]; then
    exon_bp=$(awk '{s+=$3-$2} END{print s+0}' "$exons")
    # SplitNCigarReads writes one record per exon block, and both mates
    # overlap: count read names (fragments), not records
    a1=$(samtools view -F 0x904 -q "$mapq" -L "$exons" "$bam" | cut -f1 | sort -u | wc -l)
else
    exon_bp=0; a1=NA
fi
uniq=0
for l in "${star_logs[@]}"; do
    n=$(awk -F'|' '/Uniquely mapped reads number/ {gsub(/[ \t]/,"",$2); print $2}' "$l")
    uniq=$((uniq + ${n:-0}))
done

printf 'sample\tutr3_bp\tutr3_c_cov\tutr3_c2u\tutr3_g_cov\tutr3_g2a\tapobec1_exon_bp\tapobec1_frags\tunique_frags\n' > "$out_index"
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$sample" "$utr_bp" $((pc + mc)) $((pcu + mcu)) \
    $((pg + mg)) $((pga + mga)) "$exon_bp" "$a1" "$uniq" >> "$out_index"
