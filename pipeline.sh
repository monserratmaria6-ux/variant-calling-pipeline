#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<EOF
Uso: $0 -1 R1.fastq.gz -2 R2.fastq.gz -r ref.fasta -b targets.bed -p ploidy.txt -s SEXO -o outdir [opciones]

Obligatorios:
  -1  FASTQ R1          -2  FASTQ R2
  -r  Referencia FASTA  -b  BED de regiones diana
  -p  Archivo de ploidía  -s  Sexo de la muestra (M/F)
  -o  Directorio de salida

Opciones:
  -n  Nombre de la muestra (por defecto: sample1)
  -t  Hilos (por defecto: todos)
  -d  Eliminar duplicados de PCR (en vez de solo marcarlos)
  -q  QUAL mínima (por defecto: 20)
  -m  DP mínimo (por defecto: 5)
  -h  Muestra esta ayuda
EOF
}

SAMPLE="sample1"; THREADS=$(nproc); RMDUP=0; MINQ=20; MINDP=5
R1=""; R2=""; REF=""; BED=""; PLOIDY=""; SEX=""; OUT=""

while getopts "1:2:r:b:p:s:o:n:t:q:m:dh" opt; do
  case $opt in
    1) R1=$OPTARG;; 2) R2=$OPTARG;; r) REF=$OPTARG;; b) BED=$OPTARG;;
    p) PLOIDY=$OPTARG;; s) SEX=$OPTARG;; o) OUT=$OPTARG;; n) SAMPLE=$OPTARG;;
    t) THREADS=$OPTARG;; q) MINQ=$OPTARG;; m) MINDP=$OPTARG;; d) RMDUP=1;;
    h) usage; exit 0;; *) usage; exit 1;;
  esac
done

for v in R1 R2 REF BED PLOIDY SEX OUT; do
  [[ -n "${!v}" ]] || { echo "ERROR: falta el argumento obligatorio ($v)" >&2; usage; exit 1; }
done

mkdir -p "$OUT/logs"
LOG="$OUT/logs/pipeline.log"
: > "$LOG"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

log "Inicio del pipeline para la muestra $SAMPLE"
log "Parámetros: hilos=$THREADS, QUAL>=$MINQ, DP>=$MINDP, eliminar_duplicados=$RMDUP"

# ---------- Validaciones iniciales ----------
die() { log "ERROR: $*"; exit 1; }
trap 'log "ERROR: el pipeline falló en la línea $LINENO"' ERR

check_file() { [[ -s "$1" ]] || die "no existe o está vacío: $1"; }

[[ "$SEX" =~ ^[MF]$ ]] || die "el sexo debe ser M o F (recibido: $SEX)"
[[ "$THREADS" =~ ^[0-9]+$ && "$THREADS" -ge 1 ]] || die "hilos no válido: $THREADS"

for f in "$R1" "$R2" "$REF" "$BED" "$PLOIDY"; do check_file "$f"; done
log "Archivos de entrada: OK"

for t in bwa samtools bcftools snpEff; do
  command -v "$t" >/dev/null 2>&1 || die "herramienta no encontrada en el PATH: $t"
done
log "Versiones: $(samtools --version | sed -n 1p || true) | $(bcftools --version | sed -n 1p || true)"
log "Versiones: $(bwa 2>&1 | grep -m1 Version || true) | $(snpEff -version 2>&1 | sed -n 1p || true)"
log "Herramientas: OK"

# ---------- Paso 1: índices de la referencia ----------
log "PASO 1: comprobando índices de la referencia"
missing=0
for ext in amb ann bwt pac sa; do
  [[ -s "$REF.$ext" ]] || missing=1
done
if [[ $missing -eq 1 ]]; then
  log "Falta el índice de BWA; creándolo (con un genoma humano tarda unos 40 min)"
  bwa index "$REF" 2> "$OUT/logs/bwa_index.log" || die "falló bwa index (ver $OUT/logs/bwa_index.log)"
else
  log "Índice de BWA: OK"
fi
if [[ ! -s "$REF.fai" ]]; then
  log "Creando índice .fai"
  samtools faidx "$REF" || die "falló samtools faidx"
fi
for ext in amb ann bwt pac sa fai; do check_file "$REF.$ext"; done
log "PASO 1 completado"

# ---------- Paso 2: alineamiento ----------
log "PASO 2: alineamiento con BWA-MEM"
BAMDIR="$OUT/bam"; mkdir -p "$BAMDIR"
RAW="$BAMDIR/$SAMPLE.raw.bam"

bwa mem -t "$THREADS" \
  -R "@RG\tID:$SAMPLE\tSM:$SAMPLE\tPL:ILLUMINA\tLB:lib1" \
  "$REF" "$R1" "$R2" 2> "$OUT/logs/bwa_mem.log" \
  | samtools view -b -o "$RAW" - \
  || die "falló el alineamiento (ver $OUT/logs/bwa_mem.log)"

check_file "$RAW"
samtools quickcheck -v "$RAW" || die "BAM corrupto: $RAW"
TOTAL=$(samtools view -c -F 2304 "$RAW")
MAPPED=$(samtools view -c -F 2308 "$RAW")
[[ "$TOTAL" -gt 0 ]] || die "el BAM no contiene reads"
PCT=$(awk -v m="$MAPPED" -v t="$TOTAL" 'BEGIN{printf "%.2f", 100*m/t}')
log "Reads primarios: $TOTAL; mapeados: $MAPPED ($PCT %)"
awk -v p="$PCT" 'BEGIN{exit !(p<90)}' && log "AVISO: menos del 90 % de reads mapeados; revisa la referencia o los datos" || true
log "PASO 2 completado"

# ---------- Paso 3: procesamiento del BAM ----------
log "PASO 3: fixmate, ordenado y duplicados"
FIXM="$BAMDIR/$SAMPLE.fixmate.bam"
SORT="$BAMDIR/$SAMPLE.sorted.bam"
FINAL="$BAMDIR/$SAMPLE.final.bam"

samtools fixmate -m -@ "$THREADS" "$RAW" "$FIXM" 2> "$OUT/logs/fixmate.log" \
  || die "falló samtools fixmate (ver $OUT/logs/fixmate.log)"
samtools sort -@ "$THREADS" -o "$SORT" "$FIXM" 2> "$OUT/logs/sort.log" \
  || die "falló samtools sort (ver $OUT/logs/sort.log)"
check_file "$SORT"
samtools quickcheck -v "$SORT" || die "BAM ordenado corrupto: $SORT"

if [[ "$RMDUP" -eq 1 ]]; then
  log "Eliminando duplicados de PCR (markdup -r)"
  samtools markdup -r -s -@ "$THREADS" "$SORT" "$FINAL" 2> "$OUT/logs/markdup.log" \
    || die "falló samtools markdup (ver $OUT/logs/markdup.log)"
else
  log "Marcando duplicados de PCR (sin eliminarlos)"
  samtools markdup -s -@ "$THREADS" "$SORT" "$FINAL" 2> "$OUT/logs/markdup.log" \
    || die "falló samtools markdup (ver $OUT/logs/markdup.log)"
fi

check_file "$FINAL"
samtools quickcheck -v "$FINAL" || die "BAM final corrupto: $FINAL"
samtools index "$FINAL" || die "falló samtools index"
check_file "$FINAL.bai"

N_FINAL=$(samtools view -c -F 2304 "$FINAL")
N_DUP=$(samtools view -c -f 1024 -F 2304 "$FINAL")
[[ "$N_FINAL" -gt 0 ]] || die "el BAM final no contiene reads"
log "Reads primarios en el BAM final: $N_FINAL; marcados como duplicados: $N_DUP"
log "Reads primarios antes de procesar: $TOTAL"

rm -f "$FIXM" "$SORT"
log "PASO 3 completado"

# ---------- Paso 4: llamada de variantes ----------
log "PASO 4: llamada de variantes (bcftools mpileup + call)"
VCFDIR="$OUT/vcf"; mkdir -p "$VCFDIR"
SAMPLES_FILE="$VCFDIR/samples.txt"
RAWVCF="$VCFDIR/$SAMPLE.raw.vcf.gz"
printf "%s\t%s\n" "$SAMPLE" "$SEX" > "$SAMPLES_FILE"

bcftools mpileup -Ou -f "$REF" -R "$BED" -a FORMAT/AD,FORMAT/DP "$FINAL" \
  2> "$OUT/logs/mpileup.log" \
  | bcftools call -mv -Oz --ploidy-file "$PLOIDY" -S "$SAMPLES_FILE" -o "$RAWVCF" \
  2> "$OUT/logs/call.log" \
  || die "falló la llamada de variantes (ver $OUT/logs/mpileup.log y call.log)"

check_file "$RAWVCF"
bcftools index -f "$RAWVCF" || die "falló bcftools index"
N_RAW=$(bcftools view -H "$RAWVCF" | wc -l)
[[ "$N_RAW" -gt 0 ]] || die "el VCF no contiene variantes"
log "Variantes detectadas (sin filtrar): $N_RAW"
log "PASO 4 completado"

# ---------- Paso 5: anotación y filtrado ----------
log "PASO 5: anotación con SnpEff y filtrado"
SNPEFF_DB="${SNPEFF_DB:-GRCh37.75}"
ANNVCF="$VCFDIR/$SAMPLE.annotated.vcf.gz"
FILTVCF="$VCFDIR/$SAMPLE.filtered.vcf.gz"

snpEff -Xmx4g "$SNPEFF_DB" -stats "$VCFDIR/$SAMPLE.snpeff_summary.html" "$RAWVCF" \
  2> "$OUT/logs/snpeff.log" \
  | bcftools view -Oz -o "$ANNVCF" \
  || die "falló SnpEff (ver $OUT/logs/snpeff.log)"

check_file "$ANNVCF"
bcftools index -f "$ANNVCF" || die "falló bcftools index (anotado)"
N_ANN=$(bcftools view -H "$ANNVCF" | wc -l)
[[ "$N_ANN" -eq "$N_RAW" ]] || die "la anotación cambió el número de variantes ($N_RAW -> $N_ANN)"
log "Variantes anotadas: $N_ANN (coincide con el VCF sin anotar)"

bcftools view -i "QUAL>=$MINQ && FMT/DP>=$MINDP" -Oz -o "$FILTVCF" "$ANNVCF" \
  || die "falló el filtrado"
check_file "$FILTVCF"
bcftools index -f "$FILTVCF" || die "falló bcftools index (filtrado)"
N_FILT=$(bcftools view -H "$FILTVCF" | wc -l)
log "Variantes que pasan QUAL>=$MINQ y DP>=$MINDP: $N_FILT"
log "PASO 5 completado"

# ---------- Paso 6: informe final ----------
log "PASO 6: generando el informe"
REPORT="$OUT/report.txt"

N_TOTAL=$(bcftools view -H "$ANNVCF" | wc -l)
N_Q=$(bcftools view -H -i "QUAL>=$MINQ" "$ANNVCF" | wc -l)
N_DP=$(bcftools view -H -i "FMT/DP>=$MINDP" "$ANNVCF" | wc -l)
N_HOM=$(bcftools view -H -g hom "$ANNVCF" | wc -l)
N_HET=$(bcftools view -H -g het "$ANNVCF" | wc -l)

# Impacto: cada variante se cuenta una vez, con su impacto más severo
IMPACTS=$(bcftools query -f '%INFO/ANN\n' "$ANNVCF" | awk '
  {
    if ($0 == ".") { c[5]++; next }
    n = split($0, a, ",")
    best = 4
    for (i = 1; i <= n; i++) {
      split(a[i], f, "|")
      r = (f[3]=="HIGH") ? 1 : (f[3]=="MODERATE") ? 2 : (f[3]=="LOW") ? 3 : 4
      if (r < best) best = r
    }
    c[best]++
  }
  END { print c[1]+0, c[2]+0, c[3]+0, c[4]+0, c[5]+0 }')
read -r N_HIGH N_MOD N_LOW N_MODIF N_NOANN <<< "$IMPACTS"

[[ $((N_HOM + N_HET)) -eq "$N_TOTAL" ]] \
  || log "AVISO: homocigotas + heterocigotas ($((N_HOM + N_HET))) no coincide con el total ($N_TOTAL)"
[[ $((N_HIGH + N_MOD + N_LOW + N_MODIF)) -eq "$N_TOTAL" && "$N_NOANN" -eq 0 ]] \
  || log "AVISO: los conteos de impacto no suman el total o hay variantes sin anotar"

cat > "$REPORT" <<REP
INFORME DE VARIANTES - muestra $SAMPLE
Generado: $(date '+%Y-%m-%d %H:%M:%S')

Número total de variantes detectadas:        $N_TOTAL
Variantes con QUAL >= $MINQ:                 $N_Q
Variantes con DP >= $MINDP:                  $N_DP
Variantes en homocigosis:                    $N_HOM
Variantes en heterocigosis:                  $N_HET

Variantes por impacto (el más severo de cada variante):
  HIGH:      $N_HIGH
  MODERATE:  $N_MOD
  LOW:       $N_LOW
  MODIFIER:  $N_MODIF

Información adicional:
  Variantes que pasan QUAL >= $MINQ y DP >= $MINDP a la vez: $N_FILT

Notas: cada conteo se calcula sobre el VCF anotado completo, de forma independiente.
DP es el de la muestra (FORMAT/DP).
REP

check_file "$REPORT"
log "Informe generado en $REPORT"
log "PIPELINE COMPLETADO"
