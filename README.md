# REF и ALT для SNP из GRAF 2.4

Скрипт на Python 3 определяет, какой из двух аллелей в списке маркеров GRAF совпадает с референсом **GRCh38.d1.vd1**. Он читает одну базу по каждой позиции через `pysam.FastaFile`, записывает совпавший аллель в `REF`, а второй в `ALT`. Результат представляет собой пятиколоночный TSV.

## Результат

Из 11 000 исходных SNP при подготовке исключены 1 000 маркеров хромосомы X. Из **10 000 аутосомных SNP** в итоговый TSV вошёл **9 991 вариант**. Для девяти SNP ни один исходный аллель напрямую не совпал с базой референса. Их координаты и аллели указаны в [журнале](FP_SNPs_10k_GB38.log).

Полный прогон выполнен в Linux с `pysam` 0.24.1. Итоговый TSV побайтно совпал с результатом независимого чтения исходной FASTA. Сборка Docker-образа в среде проверки не подтверждена.

## Быстрый запуск

Выполните из корня репозитория в Bash при работающем Docker в режиме Linux-контейнеров. Готовый входной TSV уже включён в репозиторий. Для запуска также нужен каталог с отдельными FASTA и индексами, например `chr1.fa` и `chr1.fa.fai`. Команды загрузки и индексирования референса приведены в [подробной инструкции](FP_SNPs_README.md#референс-и-docker).

```bash
docker build -t fp-snps .

ref_host=/mnt/data/ref/GRCh38.d1.vd1_mainChr/sepChrs
docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD:/data" \
  -v "$ref_host:/ref/GRCh38.d1.vd1_mainChr/sepChrs:ro" \
  fp-snps python3 /usr/local/bin/assign_ref_alt.py \
  --input FP_SNPs_10k_GB38_twoAllelsFormat.tsv \
  --output result.tsv \
  --log conversion.log
```

Команда создаст `result.tsv` и `conversion.log` в текущем каталоге. Чтобы вывести справку, запустите `docker run --rm fp-snps python3 /usr/local/bin/assign_ref_alt.py --help`.

## Файлы

| Файл | Содержимое |
|---|---|
| [assign_ref_alt.py](assign_ref_alt.py) | Конвертер двух аллелей в REF и ALT |
| [FP_SNPs.txt](FP_SNPs.txt) | Исходный список SNP из GRAF 2.4 |
| [FP_SNPs_10k_GB38_twoAllelsFormat.tsv](FP_SNPs_10k_GB38_twoAllelsFormat.tsv) | Подготовленный вход с координатами GRCh38 |
| [FP_SNPs_10k_GB38_REF_ALT.tsv](FP_SNPs_10k_GB38_REF_ALT.tsv) | Результат полного прогона |
| [FP_SNPs_10k_GB38.log](FP_SNPs_10k_GB38.log) | Журнал прогона с временными отметками и причинами пропусков |
| [FP_SNPs_README.md](FP_SNPs_README.md) | Команды предобработки, подготовка референса и разбор результатов |
| [Dockerfile](Dockerfile) | Образ Ubuntu 22.04 с Samtools, HTSlib, libdeflate, BCFtools, VCFtools и pysam |
