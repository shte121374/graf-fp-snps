#!/usr/bin/env python3
"""Определяет REF и ALT для биаллельных SNP по индексированным FASTA."""

import argparse
from collections import Counter
from contextlib import ExitStack
import logging
import os
from pathlib import Path
import re
import tempfile


INPUT_HEADER = "#CHROM\tPOS\tID\tallele1\tallele2"
OUTPUT_HEADER = "#CHROM\tPOS\tID\tREF\tALT"
DEFAULT_REF_DIR = Path("/ref/GRCh38.d1.vd1_mainChr/sepChrs")
CHROMOSOMES = {f"chr{number}" for number in range(1, 23)} | {"chrM", "chrX", "chrY"}
BASES = set("ACGT")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Определяет REF и ALT для биаллельных SNP по референсу GRCh38."
    )
    parser.add_argument("-i", "--input", type=Path, required=True,
                        help="входной TSV с заголовком #CHROM POS ID allele1 allele2")
    parser.add_argument("-o", "--output", type=Path, required=True,
                        help="выходной TSV с заголовком #CHROM POS ID REF ALT")
    parser.add_argument("-r", "--ref-dir", type=Path, default=DEFAULT_REF_DIR,
                        help=f"каталог chr*.fa и chr*.fa.fai (по умолчанию {DEFAULT_REF_DIR})")
    parser.add_argument("-l", "--log", type=Path,
                        help="файл для добавления журнала (журнал также выводится в stderr)")
    return parser.parse_args()


def validate_paths(args):
    protected = [args.input]
    for chrom in CHROMOSOMES:
        protected.extend(args.ref_dir / f"{chrom}.{suffix}" for suffix in ("fa", "fa.fai"))
    for path in (args.output, args.log):
        if path is None:
            continue
        resolved = path.resolve()
        for other in protected:
            if resolved == other.resolve() or (
                path.is_file() and other.is_file() and path.samefile(other)
            ):
                raise ValueError(f"{path} и {other} должны быть разными файлами")
        protected.append(path)


def parse_row(line, line_number):
    fields = line.rstrip("\n").split("\t")
    where = f"строка {line_number}"
    if len(fields) != 5:
        raise ValueError(f"{where}: ожидалось 5 столбцов, получено {len(fields)}")
    chrom, pos_text, marker, allele1, allele2 = fields
    if chrom not in CHROMOSOMES:
        raise ValueError(f"{where}: неизвестная хромосома {chrom!r}")
    if not re.fullmatch(r"[0-9]+", pos_text):
        raise ValueError(f"{where}: POS должна быть целым положительным числом")
    pos = int(pos_text)
    if pos < 1:
        raise ValueError(f"{where}: POS должна быть больше нуля")
    if not marker or any(character.isspace() for character in marker):
        raise ValueError(f"{where}: ID должен быть непустым и без пробельных символов")
    allele1, allele2 = allele1.upper(), allele2.upper()
    if allele1 not in BASES or allele2 not in BASES or allele1 == allele2:
        raise ValueError(f"{where}: ожидаются два разных однонуклеотидных аллеля A/C/G/T")
    return chrom, pos, marker, allele1, allele2


def convert(args):
    counts = Counter()
    temporary_path = None
    references = {}
    with args.input.open(encoding="utf-8-sig", newline=None) as source, ExitStack() as stack:
        header = source.readline()
        if not header:
            raise ValueError("входной файл пуст")
        if header.rstrip("\n") != INPUT_HEADER:
            raise ValueError(f"неверный заголовок; ожидалось {INPUT_HEADER!r}, получено {header.rstrip()!r}")

        try:
            from pysam import FastaFile
        except ImportError as error:
            raise ValueError("требуется pysam; запустите скрипт в подготовленном Docker-образе") from error

        try:
            with tempfile.NamedTemporaryFile(
                mode="w", encoding="utf-8", newline="\n", dir=args.output.parent,
                prefix=".assign_ref_alt-", delete=False,
            ) as output:
                temporary_path = Path(output.name)
                output.write(OUTPUT_HEADER + "\n")
                for line_number, line in enumerate(source, start=2):
                    chrom, pos, marker, allele1, allele2 = parse_row(line, line_number)
                    if chrom not in references:
                        fasta_path = args.ref_dir / f"{chrom}.fa"
                        index_path = fasta_path.with_suffix(".fa.fai")
                        for path in (fasta_path, index_path):
                            if not path.is_file():
                                raise FileNotFoundError(f"строка {line_number}: отсутствует {path}")
                        fasta = stack.enter_context(FastaFile(str(fasta_path)))
                        if chrom not in fasta.references:
                            raise ValueError(f"в {fasta_path} отсутствует запись >{chrom}")
                        references[chrom] = fasta, fasta.get_reference_length(chrom)
                        logging.info("Референс %s, длина %d", fasta_path, references[chrom][1])

                    fasta, length = references[chrom]
                    counts["total"] += 1
                    if pos > length:
                        ref, reason = "", "out_of_range"
                    else:
                        ref = fasta.fetch(chrom, pos - 1, pos).upper()
                        if len(ref) != 1:
                            raise ValueError(f"строка {line_number}: не удалось прочитать {chrom}:{pos}")
                        reason = "allele_mismatch" if ref in BASES else "ambiguous_reference"

                    if ref in (allele1, allele2):
                        alt = allele2 if ref == allele1 else allele1
                        counts["allele1" if ref == allele1 else "allele2"] += 1
                        output.write(f"{chrom}\t{pos}\t{marker}\t{ref}\t{alt}\n")
                    else:
                        counts[reason] += 1
                        logging.warning(
                            "Пропуск [%s], строка %d, %s:%d %s, FASTA=%s, аллели=%s/%s",
                            reason, line_number, chrom, pos, marker, ref or ".", allele1, allele2,
                        )
                    if counts["total"] % 1000 == 0:
                        logging.info("Проверено %d строк", counts["total"])

                if not counts["total"]:
                    raise ValueError("после заголовка нет записей")
            os.replace(temporary_path, args.output)
        finally:
            if temporary_path is not None:
                temporary_path.unlink(missing_ok=True)

    return counts


def main():
    args = parse_args()
    handler = logging.StreamHandler()
    formatter = logging.Formatter("%(asctime)s %(levelname)s %(message)s", "%Y-%m-%dT%H:%M:%S%z")
    logging.basicConfig(level=logging.INFO, handlers=[handler])
    handler.setFormatter(formatter)
    try:
        with ExitStack() as stack:
            validate_paths(args)
            if args.log is not None:
                file_handler = logging.FileHandler(args.log, encoding="utf-8")
                file_handler.setFormatter(formatter)
                logger = logging.getLogger()
                stack.callback(file_handler.close)
                stack.callback(logger.removeHandler, file_handler)
                logger.addHandler(file_handler)
            try:
                logging.info("Начало обработки. Вход=%s, выход=%s, референс=%s",
                             args.input, args.output, args.ref_dir)
                counts = convert(args)
            except (OSError, ValueError, RuntimeError, OverflowError) as error:
                logging.error("Обработка прервана. %s", error)
                return 1

            written = counts["allele1"] + counts["allele2"]
            logging.info(
                "Готово. Проверено=%d, записано=%d (REF=allele1: %d, REF=allele2: %d), "
                "пропущено=%d (расхождение: %d, неоднозначная база: %d, вне хромосомы: %d)",
                counts["total"], written, counts["allele1"], counts["allele2"],
                counts["total"] - written, counts["allele_mismatch"],
                counts["ambiguous_reference"], counts["out_of_range"],
            )
            return 0
    except (OSError, ValueError, RuntimeError) as error:
        logging.error("%s", error)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
