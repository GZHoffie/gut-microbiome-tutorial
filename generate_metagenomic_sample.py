"""
Generate a synthetic metagenomic sample using Badread.

Example:
    python data/generate_metagenomic_sample.py references/*.fna \
        --average-coverage 1 -o data/reads/sample
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import os
import re
import subprocess
from pathlib import Path
import shutil
import tempfile


COPY_BUFFER_SIZE = 16 * 1024 * 1024


class MetagenomicSampleGenerator:
    def __init__(self) -> None:
        pass

    def generate_sample(
        self,
        references,
        output_prefix,
        total_read_num=None,
        average_coverage=None,
        distribution="log_normal",
        average_read_length=2000,
        read_length_std=1000,
        read_identity=96,
        num_threads=None,
        single_thread_coverage_threshold=5,
        seed=None,
        badread_error_model=None,
        badread_qscore_model=None,
    ):
        """
        Generate a metagenomic sample.

        Install badread with
        ```bash
        pip3 install git+https://github.com/rrwick/Badread.git
        ```
        before running this function.

        Args:
            - references (List[str]): list of file names containing the references in the metagenomic sample.
            - output_prefix (str): path prefix for the output files.
            - total_read_num (int): total number of reads in the generated sample.
            - average_coverage (float): sequencing coverage for a reference with
              uniform abundance. Actual per-reference coverage is
              abundance / (1 / number of references) * average_coverage.
            - distribution (either "uniform" or "log_normal"): the distribution of abundance.
            - num_threads (int): maximum number of concurrent Badread workers
              for the sample.
            - single_thread_coverage_threshold (float): use one Badread worker for
              references whose actual coverage is below this threshold, and keep
              each parallel coverage chunk at or above this threshold.
            - seed (int): random seed for reproducible abundances and Badread chunks.
            - read_identity (float or str): a single mean identity percentage,
              or a complete two- or three-value Badread identity distribution.
            - badread_error_model (str): optional Badread --error_model value.
            - badread_qscore_model (str): optional Badread --qscore_model value.

        Writes the generated reads to ``OUTPUT_PREFIX.fastq`` and a shuffled,
        renamed copy to ``OUTPUT_PREFIX_anonymized.fastq``.
        """
        if num_threads is None:
            num_threads = os.cpu_count() or 1
        rng = np.random.default_rng(seed)

        output_prefix = Path(output_prefix)
        output_prefix.parent.mkdir(parents=True, exist_ok=True)
        fastq_path = Path(f"{output_prefix}.fastq")
        anonymized_fastq_path = Path(f"{output_prefix}_anonymized.fastq")
        label_path = Path(f"{output_prefix}.label")
        abundance_path = Path(f"{output_prefix}_abundance.csv")

        # decide abundance of the sample
        total_species_num = len(references)
        if distribution == "log_normal":
            species_abundance = rng.lognormal(0, 1, total_species_num)
            species_abundance = species_abundance / np.sum(species_abundance)
            #species_abundance = np.sort(species_abundance)
        else:
            species_abundance = np.ones(total_species_num) / total_species_num


        fastq_path.write_bytes(b"")
        reference_jobs = []

        for species_index, file in enumerate(references):
            print("Simulating reads from file", file)
            if total_read_num is not None:
                target_bases = int(
                    species_abundance[species_index]
                    * total_read_num
                    * average_read_length
                )
                quantities = self._split_integer_quantity(target_bases, num_threads)
            elif average_coverage is not None:
                actual_coverage = (
                    species_abundance[species_index]
                    * total_species_num
                    * average_coverage
                )
                genome_threads = self._threads_for_coverage(
                    actual_coverage,
                    num_threads,
                    single_thread_coverage_threshold,
                )
                per_thread_coverage = actual_coverage / genome_threads
                quantities = [f"{per_thread_coverage:g}x"] * genome_threads
                print(
                    f"  abundance={species_abundance[species_index]:.6g}, "
                    f"actual_coverage={actual_coverage:g}x, "
                    f"badread_workers={genome_threads}"
                )

            reference_jobs.append(
                {
                    "reference": file,
                    "accession": Path(file).stem,
                    "abundance": species_abundance[species_index],
                    "quantities": quantities,
                    "read_count": 0,
                    "seeds": self._chunk_seeds(rng, seed, len(quantities)),
                }
            )

        total_reads = self._simulate_badread_jobs(
            reference_jobs=reference_jobs,
            fastq_path=fastq_path,
            average_read_length=average_read_length,
            read_length_std=read_length_std,
            read_identity=read_identity,
            num_threads=num_threads,
            badread_error_model=badread_error_model,
            badread_qscore_model=badread_qscore_model,
        )

        self._create_anonymized_fastq(
            input_path=fastq_path,
            output_path=anonymized_fastq_path,
            read_count=total_reads,
            rng=rng,
        )

        with open(label_path, 'w') as f:
            for job in reference_jobs:
                f.write(f"{job['accession']}\n" * job["read_count"])

        with open(abundance_path, 'w') as f:
            f.write("accession,abundance\n")
            for job in reference_jobs:
                f.write(job["accession"] + "," + str(job["abundance"]) + "\n")

    def _split_integer_quantity(self, target_quantity, num_threads):
        if target_quantity <= 0:
            return []

        base_quantity, extra = divmod(target_quantity, num_threads)
        quantities = []
        for thread_index in range(num_threads):
            quantity = base_quantity + (1 if thread_index < extra else 0)
            if quantity > 0:
                quantities.append(str(quantity))
        return quantities

    def _chunk_seeds(self, rng, seed, chunk_count):
        if seed is None:
            return [None] * chunk_count
        return [
            int(rng.integers(1, np.iinfo(np.int32).max))
            for _ in range(chunk_count)
        ]

    def _threads_for_coverage(
        self,
        actual_coverage,
        num_threads,
        single_thread_coverage_threshold,
    ):
        if actual_coverage < single_thread_coverage_threshold:
            return 1
        return max(
            1,
            min(num_threads, int(actual_coverage // single_thread_coverage_threshold)),
        )

    def _simulate_badread_jobs(
        self,
        reference_jobs,
        fastq_path,
        average_read_length,
        read_length_std,
        read_identity,
        num_threads,
        badread_error_model,
        badread_qscore_model,
    ):
        chunk_jobs = []
        for job_index, job in enumerate(reference_jobs):
            job["chunk_paths"] = []
            job["read_counts"] = [0] * len(job["quantities"])
            for chunk_index, quantity in enumerate(job["quantities"]):
                chunk_jobs.append(
                    (
                        job_index,
                        chunk_index,
                        job["reference"],
                        quantity,
                        job["seeds"][chunk_index],
                    )
                )

        if not chunk_jobs:
            return 0

        max_workers = min(num_threads, len(chunk_jobs))
        print(
            f"Running {len(chunk_jobs)} Badread chunk(s) with up to "
            f"{max_workers} worker(s)"
        )

        with tempfile.TemporaryDirectory(
            prefix=f"{fastq_path.stem}_badread_",
            dir=fastq_path.parent,
        ) as temp_dir_name:
            temp_dir = Path(temp_dir_name)
            for job_index, job in enumerate(reference_jobs):
                job["chunk_paths"] = [
                    temp_dir / f"reference_{job_index}_chunk_{chunk_index}.fastq"
                    for chunk_index in range(len(job["quantities"]))
                ]

            if max_workers == 1:
                for job_index, chunk_index, reference, quantity, seed in chunk_jobs:
                    job = reference_jobs[job_index]
                    job["read_counts"][chunk_index] = self._run_badread_chunk(
                        reference=reference,
                        quantity=quantity,
                        chunk_path=job["chunk_paths"][chunk_index],
                        average_read_length=average_read_length,
                        read_length_std=read_length_std,
                        read_identity=read_identity,
                        seed=seed,
                        badread_error_model=badread_error_model,
                        badread_qscore_model=badread_qscore_model,
                    )
            else:
                with ThreadPoolExecutor(max_workers=max_workers) as executor:
                    futures = {
                        executor.submit(
                            self._run_badread_chunk,
                            reference=reference,
                            quantity=quantity,
                            chunk_path=reference_jobs[job_index]["chunk_paths"][
                                chunk_index
                            ],
                            average_read_length=average_read_length,
                            read_length_std=read_length_std,
                            read_identity=read_identity,
                            seed=seed,
                            badread_error_model=badread_error_model,
                            badread_qscore_model=badread_qscore_model,
                        ): (job_index, chunk_index)
                        for job_index, chunk_index, reference, quantity, seed in chunk_jobs
                    }

                    for future in as_completed(futures):
                        job_index, chunk_index = futures[future]
                        reference_jobs[job_index]["read_counts"][
                            chunk_index
                        ] = future.result()

            with open(fastq_path, "ab") as output_fastq:
                for job in reference_jobs:
                    for chunk_path in job["chunk_paths"]:
                        with open(chunk_path, "rb") as chunk_file:
                            shutil.copyfileobj(
                                chunk_file, output_fastq, length=COPY_BUFFER_SIZE
                            )
                    job["read_count"] = sum(job["read_counts"])

        return sum(job["read_count"] for job in reference_jobs)

    def _run_badread_chunk(
        self,
        reference,
        quantity,
        chunk_path,
        average_read_length,
        read_length_std,
        read_identity,
        seed,
        badread_error_model,
        badread_qscore_model,
    ):
        log_path = chunk_path.with_suffix(".log")
        command = [
            "badread",
            "simulate",
            "--reference",
            str(reference),
            "--quantity",
            quantity,
            "--length",
            f"{average_read_length},{read_length_std}",
            "--identity",
            self._format_read_identity(read_identity),
            "--glitches",
            "0,0,0",
            "--junk_reads",
            "0",
            "--random_reads",
            "0",
            "--chimeras",
            "0",
        ]
        if badread_error_model is not None:
            command.extend(["--error_model", badread_error_model])
        if badread_qscore_model is not None:
            command.extend(["--qscore_model", badread_qscore_model])
        if seed is not None:
            command.extend(["--seed", str(seed)])
        with open(chunk_path, "wb") as output_file, open(log_path, "wb") as log_file:
            result = subprocess.run(command, stdout=output_file, stderr=log_file)

        if result.returncode != 0:
            log_text = log_path.read_text(errors="replace")
            raise RuntimeError(
                "Badread failed for "
                f"{reference} with quantity {quantity}: {log_text}"
            )

        return self._count_badread_log_reads(log_path, chunk_path)

    def _format_read_identity(self, read_identity):
        identity = str(read_identity)
        if "," in identity:
            return identity
        return f"{identity},100,0"

    def _count_badread_log_reads(self, log_path, fastq_path):
        log_text = log_path.read_text(errors="replace")
        read_counts = re.findall(r"Simulating:\s+([\d,]+)\s+reads?", log_text)
        if read_counts:
            return int(read_counts[-1].replace(",", ""))

        return self._count_fastq_reads(fastq_path)

    def _count_fastq_reads(self, fastq_path):
        line_count = 0
        with open(fastq_path, "rb") as fastq_file:
            for _ in fastq_file:
                line_count += 1
        return line_count // 4

    def _create_anonymized_fastq(
        self,
        input_path,
        output_path,
        read_count,
        rng,
    ):
        """Shuffle FASTQ records and replace their identifiers."""
        offsets = np.empty(read_count, dtype=np.uint64)

        with open(input_path, "rb") as input_fastq:
            for read_index in range(read_count):
                offsets[read_index] = input_fastq.tell()
                record = [input_fastq.readline() for _ in range(4)]
                if (
                    any(line == b"" for line in record)
                    or not record[0].startswith(b"@")
                    or not record[2].startswith(b"+")
                ):
                    raise ValueError(
                        f"Invalid FASTQ record {read_index} in {input_path}"
                    )

            if input_fastq.readline() != b"":
                raise ValueError(
                    f"FASTQ read count for {input_path} exceeds the expected "
                    f"count of {read_count}"
                )

            rng.shuffle(offsets)
            with open(output_path, "wb") as output_fastq:
                for anonymous_index, offset in enumerate(offsets):
                    input_fastq.seek(int(offset))
                    input_fastq.readline()
                    sequence = input_fastq.readline()
                    input_fastq.readline()
                    quality = input_fastq.readline()

                    output_fastq.write(f"@read{anonymous_index}\n".encode())
                    output_fastq.write(sequence)
                    output_fastq.write(b"+\n")
                    output_fastq.write(quality)


def positive_int(value):
    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("must be greater than zero")
    return parsed


def positive_float(value):
    parsed = float(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("must be greater than zero")
    return parsed


def identity_distribution(value):
    parts = value.split(",")
    if len(parts) not in (1, 2, 3):
        raise argparse.ArgumentTypeError(
            "must be a mean identity or a comma-separated Badread "
            "mean,stdev or mean,max,stdev distribution"
        )
    try:
        parsed = [float(part) for part in parts]
    except ValueError as error:
        raise argparse.ArgumentTypeError("values must be numbers") from error
    if parsed[0] <= 0 or any(part < 0 for part in parsed[1:]):
        raise argparse.ArgumentTypeError(
            "the mean must be greater than zero and other values cannot be negative"
        )
    return value


def nonnegative_int(value):
    parsed = int(value)
    if parsed < 0:
        raise argparse.ArgumentTypeError("must be greater than or equal to zero")
    return parsed


def parse_args():
    parser = argparse.ArgumentParser(
        description="Generate a synthetic metagenomic sample using Badread."
    )
    parser.add_argument(
        "references",
        nargs="+",
        type=Path,
        help="Reference genome FASTA files to include in the sample.",
    )
    parser.add_argument(
        "-o",
        "--output-prefix",
        type=Path,
        required=True,
        help=(
            "Output path prefix. The script writes PREFIX.fastq, "
            "PREFIX_anonymized.fastq, PREFIX.label, and PREFIX_abundance.csv."
        ),
    )
    quantity_group = parser.add_mutually_exclusive_group(required=True)
    quantity_group.add_argument(
        "--total-read-num",
        type=positive_int,
        help="Total number of reads to distribute among the references.",
    )
    quantity_group.add_argument(
        "--average-coverage",
        type=positive_float,
        help=(
            "Sequencing coverage for a genome with uniform abundance. Actual "
            "per-genome coverage is abundance / (1 / number of genomes) * "
            "average coverage."
        ),
    )
    parser.add_argument(
        "--distribution",
        choices=("uniform", "log_normal"),
        default="log_normal",
        help="Species abundance distribution (default: log_normal).",
    )
    parser.add_argument(
        "--average-read-length",
        type=positive_int,
        default=2000,
        help="Average simulated read length (default: 2000).",
    )
    parser.add_argument(
        "--read-length-std",
        type=positive_int,
        default=1000,
        help="Simulated read-length standard deviation (default: 1000).",
    )
    parser.add_argument(
        "--read-identity",
        type=identity_distribution,
        default="96",
        help=(
            "A mean read identity percentage, or a complete Badread identity "
            "distribution such as '30,3' (default: 96, expanded to 96,100,0)."
        ),
    )
    parser.add_argument(
        "--num-threads",
        type=positive_int,
        default=os.cpu_count() or 1,
        help="Maximum number of concurrent Badread workers (default: CPU count).",
    )
    parser.add_argument(
        "--single-thread-coverage-threshold",
        type=positive_float,
        default=5,
        help=(
            "Use one Badread worker for genomes with actual coverage below this "
            "threshold, and avoid smaller per-worker coverage chunks "
            "(default: 5). Only applies with --average-coverage."
        ),
    )
    parser.add_argument(
        "--seed",
        type=nonnegative_int,
        help="Random seed for reproducible abundances and Badread chunks.",
    )
    parser.add_argument(
        "--badread-error-model",
        help=(
            "Optional Badread --error_model value. For faster approximate "
            "simulation, use 'random'. Default: Badread default."
        ),
    )
    parser.add_argument(
        "--badread-qscore-model",
        help=(
            "Optional Badread --qscore_model value. For faster approximate "
            "simulation, use 'ideal'. Default: Badread default."
        ),
    )
    return parser.parse_args()


def main():
    args = parse_args()

    g = MetagenomicSampleGenerator()
    g.generate_sample(
        references=args.references,
        output_prefix=args.output_prefix,
        total_read_num=args.total_read_num,
        average_coverage=args.average_coverage,
        distribution=args.distribution,
        average_read_length=args.average_read_length,
        read_length_std=args.read_length_std,
        read_identity=args.read_identity,
        num_threads=args.num_threads,
        single_thread_coverage_threshold=args.single_thread_coverage_threshold,
        seed=args.seed,
        badread_error_model=args.badread_error_model,
        badread_qscore_model=args.badread_qscore_model,
    )


if __name__ == "__main__":
    main()
