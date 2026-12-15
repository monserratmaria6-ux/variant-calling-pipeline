# Pipeline de análisis de variantes (exoma/panel de captura)

Pipeline en Bash que va de FASTQ pareados a un informe de variantes: alineamiento, procesamiento del BAM, llamada de variantes, anotación y filtrado. Cada paso se valida y queda registrado en un log.

## Flujo

1. **Índices de la referencia**: comprueba los índices de BWA y `.fai`, y los crea si faltan.
2. **Alineamiento**: `bwa mem` con *read group*. Valida el BAM (`quickcheck`, reads totales, % mapeado con aviso si es < 90 %).
3. **Procesamiento del BAM**: `samtools fixmate -m`, `sort` y `markdup`. Con `-d` los duplicados de PCR se eliminan; sin él, solo se marcan.
4. **Llamada de variantes**: `bcftools mpileup` + `call` restringido al BED de captura y con la ploidía según el sexo de la muestra.
5. **Anotación y filtrado**: SnpEff (por defecto `GRCh37.75`) y filtro por QUAL y DP con `bcftools`.
6. **Informe**: `report.txt` con los conteos finales.

## Requisitos

bwa, samtools, bcftools y snpEff (probado con bwa 0.7.19, samtools 1.25, bcftools 1.25 y SnpEff 5.4c).

```bash
conda env create -f environment.yml
conda activate varcall
snpEff download GRCh37.75
```

## Uso

```bash
./pipeline.sh -1 R1.fastq.gz -2 R2.fastq.gz \
  -r hs37d5.fasta -b TargetRegions.bed -p ploidy.txt \
  -s F -o results/muestra1
```

| Opción | Descripción | Por defecto |
|---|---|---|
| `-1`, `-2` | FASTQ R1 y R2 | obligatorio |
| `-r` | Referencia FASTA | obligatorio |
| `-b` | BED de regiones diana | obligatorio |
| `-p` | Archivo de ploidía (formato bcftools) | obligatorio |
| `-s` | Sexo de la muestra (M/F) | obligatorio |
| `-o` | Directorio de salida | obligatorio |
| `-n` | Nombre de la muestra | `sample1` |
| `-t` | Hilos | todos |
| `-d` | Eliminar duplicados de PCR | solo marcar |
| `-q` | QUAL mínima | 20 |
| `-m` | DP mínimo | 5 |

La base de datos de SnpEff se cambia con la variable `SNPEFF_DB`.

## Salidas

```
<outdir>/
├── report.txt          # informe final
├── bam/                # BAM crudo y BAM final con su índice
├── vcf/                # VCF crudo, anotado y filtrado, y resumen de SnpEff
└── logs/               # pipeline.log y un log por herramienta
```

## Validaciones

- Argumentos obligatorios, sexo (M/F) y número de hilos.
- Archivos de entrada existentes y no vacíos; herramientas instaladas (con sus versiones en el log).
- Índices de la referencia, integridad de cada BAM y presencia de reads.
- El VCF contiene variantes, y la anotación conserva el número de variantes.
- Coherencia del informe: homocigotas + heterocigotas = total, y la suma de impactos = total.
- Si un paso falla, el script se detiene y el log indica el paso y la línea.

## Decisiones de diseño

- **DP**: se usa `FORMAT/DP` (reads que sostienen el genotipo de la muestra), no el `DP` de INFO.
- **Conteos independientes**: cada cifra del informe se calcula sobre el VCF anotado completo. "QUAL >= 20" y "DP >= 5" no se exigen a la vez; el informe añade aparte cuántas variantes cumplen ambas.
- **Impacto**: SnpEff da una anotación por transcrito, y cada variante se cuenta una sola vez con su impacto más severo (HIGH > MODERATE > LOW > MODIFIER).
- **Duplicados**: `bcftools mpileup` ignora por defecto los reads marcados como duplicados, así que `-d` solo cambia el BAM final.
- **Sexo**: la ploidía de X, Y y MT depende del sexo, que hay que indicar. En los datos de prueba se estimó con `samtools idxstats` (23.194 reads en X y 42 en Y, compatible con una muestra femenina).

## Resultados con los datos de prueba

Ejecución sobre 292.608 pares de reads, con el BED de captura y hs37d5:

| Métrica | Valor |
|---|---|
| Reads mapeados | 99,80 % |
| Duplicados | 473 |
| Variantes detectadas | 17.637 |
| QUAL >= 20 | 4.892 |
| DP >= 5 | 123 |
| QUAL >= 20 y DP >= 5 | 93 |
| Homocigosis / heterocigosis | 16.760 / 877 |
| HIGH / MODERATE / LOW / MODIFIER | 173 / 3.867 / 4.290 / 9.307 |

## Limitaciones

- La cobertura de los datos de prueba es muy baja, y la mayoría de las llamadas se apoyan en 1-4 reads. Por eso solo 123 variantes alcanzan DP >= 5 y el 95 % salen como homocigotas (con un solo read no se puede ver el segundo alelo). No es un fallo del pipeline.
- El llamador es `bcftools`. FreeBayes, GATK o DeepVariant no están implementados.
- Los FASTQ deben estar pareados.
