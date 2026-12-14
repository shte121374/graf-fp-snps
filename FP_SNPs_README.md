# Определение REF и ALT для FP SNPs из GRAF 2.4

`assign_ref_alt.py` принимает TSV с двумя аллелями на вариант и определяет их
порядок по референсу человека GRCh38.d1.vd1. Для каждой позиции скрипт читает
одну базу из индексированной FASTA через `pysam.FastaFile`. Позиция `POS` в TSV
считается с единицы, поэтому в `fetch()` передаётся полуоткрытый интервал
`[POS - 1, POS)`. Совпавший аллель записывается в `REF`, второй в `ALT`.

Источники данных и документации — [GRAF 2.4 на сайте dbGaP](https://ncbi.nlm.nih.gov/projects/gap/cgi-bin/Software.cgi),
[описание GRAF 2.4](https://ncbi.nlm.nih.gov/projects/gap/cgi-bin/GRAF_README.html),
[статья о наборе FP SNPs](https://doi.org/10.1371/journal.pone.0179106),
[референсные файлы GDC](https://gdc.cancer.gov/about-data/gdc-data-processing/gdc-reference-files)
и [документация pysam.FastaFile](https://pysam.readthedocs.io/en/stable/api.html#pysam.FastaFile).

## Подготовка входного TSV

Все команды выполняются в Bash из каталога с файлами задания. Исходный
`FP_SNPs.txt` уже приложен. Чтобы повторно извлечь его из архива, скачайте ZIP
по официальной ссылке GRAF 2.4 и распакуйте только нужный файл. Ссылка NCBI
отдаёт ZIP с `data/FP_SNPs.txt`, а документация GRAF также описывает поставку
в виде `GrafPkg.tar.gz`.

```bash
archive_dir=$(mktemp -d)
curl -fL 'https://ncbi.nlm.nih.gov/projects/gap/cgi-bin/GetZip.cgi?zip_name=GRAF_files.zip' \
  -o "$archive_dir/GRAF_files.zip"
unzip -p "$archive_dir/GRAF_files.zip" data/FP_SNPs.txt > "$archive_dir/FP_SNPs.txt"
cp "$archive_dir/FP_SNPs.txt" FP_SNPs.txt
```

Для поставки в виде `GrafPkg.tar.gz` команда извлечения
`tar -xOf GrafPkg.tar.gz data/FP_SNPs.txt > FP_SNPs.txt` читает ту же запись из
архива. Точное имя записи можно посмотреть через `tar -tzf GrafPkg.tar.gz`.

Посмотрите заголовок, первые и последние записи и число строк.

```bash
head -n 4 FP_SNPs.txt
tail -n 3 FP_SNPs.txt
wc -l FP_SNPs.txt
```

В исходнике шесть столбцов, разделённых табуляцией:
`rs#`, `chromosome`, `GB37_position`, `GB38_position`, `allele1`, `allele2`.
Следующая команда проверяет заголовок и строки, выбирает координаты из
четвёртого столбца, меняет порядок полей и добавляет префиксы `chr` и `rs`.
Строки с номером хромосомы `23` относятся к X и исключаются. Готовый TSV
записывается после проверки, что во входе 10 000 аутосомных SNP и 1 000 SNP
хромосомы X. Порядок оставшихся записей совпадает с исходным.

```bash
set -euo pipefail

input=FP_SNPs.txt
prepared=FP_SNPs_10k_GB38_twoAllelsFormat.tsv
tmp=$(mktemp "${prepared}.XXXXXX")
trap 'rm -f -- "$tmp"' EXIT

LC_ALL=C awk '
    BEGIN { FS = OFS = "\t" }
    { sub(/\r$/, "") }
    NR == 1 {
        if ($0 != "rs#\tchromosome\tGB37_position\tGB38_position\tallele1\tallele2") exit 1
        print "#CHROM", "POS", "ID", "allele1", "allele2"
        next
    }
    NF != 6 || $1 !~ /^[0-9]+$/ || $2 !~ /^[0-9]+$/ ||
    $4 !~ /^[1-9][0-9]*$/ || $5 !~ /^[ACGT]$/ || $6 !~ /^[ACGT]$/ ||
    $5 == $6 || $2 < 1 || $2 > 23 { exit 1 }
    $2 == 23 { x++; next }
    { print "chr" $2, $4, "rs" $1, $5, $6; autosomes++ }
    END {
        if (autosomes != 10000 || x != 1000) exit 1
    }
' "$input" > "$tmp"

mv -- "$tmp" "$prepared"
wc -l "$prepared"
```

## Референс и Docker

Соберите образ из приложенного Dockerfile. В финальном слое образа
устанавливается `pysam==0.24.1`, скрипт копируется в `/usr/local/bin`.

```bash
docker build -t fp-snps .
```

Если на хосте уже есть пары `chr1.fa` / `chr1.fa.fai` и аналогичные пары для
остальных основных хромосом, переходите к запуску. Для подготовки с нуля
скачайте архив GDC и проверьте опубликованную контрольную сумму MD5. Оставьте
FASTA в рабочем каталоге на время нарезки и индексирования. На диске
понадобится несколько гигабайт свободного места.

```bash
set -euo pipefail
ref_work=$(mktemp -d)
curl -fL 'https://api.gdc.cancer.gov/data/254f697d-310d-4d7d-a27b-27fbf767a834' \
  -o "$ref_work/GRCh38.d1.vd1.fa.tar.gz"
(
  cd "$ref_work"
  printf '%s  %s\n' 3ffbcfe2d05d43206f57f81ebb251dc9 GRCh38.d1.vd1.fa.tar.gz | md5sum -c -
  tar -xzf GRCh38.d1.vd1.fa.tar.gz GRCh38.d1.vd1.fa
)

ref_host=/mnt/data/ref/GRCh38.d1.vd1_mainChr/sepChrs
mkdir -p "$ref_host"
docker run --rm --user "$(id -u):$(id -g)" \
  -v "$ref_work:/source" -v "$ref_host:/ref-output" fp-snps \
  bash -euc '
    samtools faidx /source/GRCh38.d1.vd1.fa
    for chrom in chr{1..22} chrM chrX chrY; do
      samtools faidx /source/GRCh38.d1.vd1.fa "$chrom" > "/ref-output/$chrom.fa"
      samtools faidx "/ref-output/$chrom.fa"
    done
  '
```

Сначала `samtools faidx` индексирует исходную FASTA, затем извлекает 25
основных хромосом и создаёт индекс для каждого отдельного файла. Имя
последовательности в каждой FASTA должно совпадать с именем хромосомы
в TSV, например `chr1`. При конвертации каталог с референсом монтируется
только для чтения.

```bash
docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD:/data" \
  -v /mnt/data/ref/GRCh38.d1.vd1_mainChr/sepChrs:/ref/GRCh38.d1.vd1_mainChr/sepChrs:ro \
  fp-snps python3 /usr/local/bin/assign_ref_alt.py \
  --input FP_SNPs_10k_GB38_twoAllelsFormat.tsv \
  --output FP_SNPs_10k_GB38_REF_ALT.tsv \
  --log FP_SNPs_10k_GB38.log
```

Справка доступна по `-h` и `--help`. При запуске вне образа под Linux
установите `pysam==0.24.1`, вызовите `python3 assign_ref_alt.py` с теми же
параметрами и передайте путь к референсу через `--ref-dir`.

## Журнал и выходной файл

Вход читается с окончаниями строк LF, CRLF или CR. Скрипт проверяет точный
порядок и имена столбцов в заголовке, число полей, хромосому, положительную
координату, ID и наличие двух разных однонуклеотидных аллелей. Ошибка
формата, отсутствие файла или ошибка чтения FASTA прерывают программу
с кодом 1. Выходной файл заменяется после завершения чтения и записи.

Журнал содержит дату, время и смещение часового пояса, начало работы,
открытые файлы FASTA, ход обработки и итоговые счётчики. Сообщения пишутся
в stderr и добавляются в файл `--log`, если он задан. Если база референса
расходится с обоими аллелями, неоднозначна или позиция лежит за пределами
хромосомы, строка пропускается. Предупреждение содержит номер строки,
координату, ID и исходные аллели. Такое завершение имеет код 0. Сравнение
выполняется напрямую с базой FASTA и сохраняет идентичность входных
аллелей. Регистр букв нормализуется к верхнему.

Результат записывается в пятиколоночный TSV с заголовком
`#CHROM<TAB>POS<TAB>ID<TAB>REF<TAB>ALT` и окончаниями LF. Для записи в
формате VCF понадобятся дополнительные обязательные столбцы и заголовки.

## Результат для GRAF 2.4

| Этап | Число вариантов |
|---|---:|
| Исходный `FP_SNPs.txt` | 11 000 |
| Исключены при предобработке, хромосома X | 1 000 |
| Проверены по GRCh38.d1.vd1 | 10 000 |
| Записаны в `FP_SNPs_10k_GB38_REF_ALT.tsv` | 9 991 |
| REF совпал с `allele1` | 3 650 |
| REF совпал с `allele2` | 6 341 |
| Пропущены из-за расхождения с обоими исходными аллелями | 9 |

У всех девяти пропущенных SNP база GRCh38 присутствует среди комплементов
исходной пары. Это совместимо с тем, что аллели указаны для обратной цепи.
В итоговую таблицу включены только прямые совпадения. Неоднозначных баз
и позиций за пределами хромосом среди этих 10 000 SNP не было.

| Хромосома | POS (GRCh38) | ID | База GRCh38 | Исходные аллели |
|---|---:|---|:---:|:---:|
| chr1 | 145899155 | rs2274617 | G | T/C |
| chr10 | 47420743 | rs4342964 | G | T/C |
| chr10 | 47320207 | rs11204215 | T | C/A |
| chr10 | 47268342 | rs12414155 | A | T/C |
| chr10 | 47099482 | rs2790937 | T | G/A |
| chr10 | 46031829 | rs10994675 | C | A/G |
| chr11 | 54678670 | rs527464 | G | C/T |
| chr15 | 22907410 | rs7174982 | G | T/C |
| chr15 | 22832212 | rs4778334 | A | T/C |

В `FP_SNPs_10k_GB38_REF_ALT.tsv` 9 992 строки с учётом заголовка.
Варианты сохранены в порядке входного TSV. Журнал прогона находится в
`FP_SNPs_10k_GB38.log`.

Для контрольного прогона использованы Python 3.12 и `pysam` 0.24.1 в
Linux. Архив FASTA проверен по опубликованной GDC контрольной сумме MD5.
Все результаты `REF` и `ALT` дополнительно сверены прямым чтением исходной
FASTA. Сборка Docker-образа в этой среде не проверена.
