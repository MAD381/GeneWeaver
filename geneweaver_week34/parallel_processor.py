"""
GeneWeaver - Day 2
Dask-based parallel FASTA processing.

Features:
1. Read DNA sequences from FASTA files.
2. Split sequences into chunks.
3. Calculate GC content in parallel.
4. Validate DNA bases.
5. Save results to CSV.
"""

from pathlib import Path
import csv

from Bio import SeqIO
from dask import compute, delayed

VALID_BASES = set("ATGCN")


def calculate_gc_content(sequence):
    """Calculate GC percentage of a DNA sequence."""

    sequence = str(sequence).upper()

    if not sequence:
        return 0.0

    gc_count = sequence.count("G") + sequence.count("C")

    return round((gc_count / len(sequence)) * 100, 2)


def validate_sequence(sequence):
    """Check whether a DNA sequence contains valid bases."""

    sequence = str(sequence).upper()

    return all(base in VALID_BASES for base in sequence)


def process_chunk(record_id, chunk_number, sequence):
    """Analyse one DNA sequence chunk."""

    sequence = str(sequence).upper()

    return {
        "sequence_id": record_id,
        "chunk_number": chunk_number,
        "length": len(sequence),
        "gc_content": calculate_gc_content(sequence),
        "is_valid": validate_sequence(sequence),
    }


def split_sequence(sequence, chunk_size=1000, overlap=100):
    """Split a DNA sequence into overlapping chunks."""

    if chunk_size <= 0:
        raise ValueError("chunk_size must be greater than zero")

    if overlap < 0 or overlap >= chunk_size:
        raise ValueError("overlap must be non-negative and smaller than chunk_size")

    sequence = str(sequence).upper()

    if not sequence:
        return []

    step = chunk_size - overlap

    chunks = []

    for start in range(0, len(sequence), step):
        chunk = sequence[start : start + chunk_size]

        if chunk:
            chunks.append(chunk)

    return chunks


def process_fasta_parallel(
    input_file,
    output_dir="outputs/week34",
    chunk_size=1000,
    overlap=100,
    scheduler="threads",
):
    """
    Process FASTA records using Dask parallel computation.

    Supported schedulers:
    - threads
    - processes
    - synchronous
    """

    input_path = Path(input_file)
    output_path = Path(output_dir)

    if not input_path.exists():
        raise FileNotFoundError(f"FASTA file not found: {input_path}")

    if scheduler not in {"threads", "processes", "synchronous"}:
        raise ValueError("Unsupported Dask scheduler")

    if chunk_size <= 0:
        raise ValueError("chunk_size must be greater than zero")

    if overlap < 0 or overlap >= chunk_size:
        raise ValueError("overlap must be non-negative and smaller than chunk_size")

    output_path.mkdir(parents=True, exist_ok=True)

    tasks = []

    record_count = 0

    for record in SeqIO.parse(str(input_path), "fasta"):

        record_count += 1

        chunks = split_sequence(record.seq, chunk_size, overlap)

        for index, chunk in enumerate(chunks, start=1):

            task = delayed(process_chunk)(record.id, index, chunk)

            tasks.append(task)

    if not tasks:
        raise ValueError("No DNA sequences found in FASTA file")

    results = compute(*tasks, scheduler=scheduler)

    csv_file = output_path / "parallel_results.csv"

    fieldnames = ["sequence_id", "chunk_number", "length", "gc_content", "is_valid"]

    with open(csv_file, "w", newline="", encoding="utf-8") as file:

        writer = csv.DictWriter(file, fieldnames=fieldnames)

        writer.writeheader()
        writer.writerows(results)

    valid_count = sum(1 for result in results if result["is_valid"])

    summary = {
        "records_processed": record_count,
        "chunks_processed": len(results),
        "valid_chunks": valid_count,
        "invalid_chunks": len(results) - valid_count,
        "csv_file": str(csv_file),
        "scheduler": scheduler,
    }

    return summary


if __name__ == "__main__":

    result = process_fasta_parallel(
        input_file="data/sample.fasta",
        output_dir="outputs/day2",
        chunk_size=1000,
        overlap=100,
        scheduler="threads",
    )

    print("\nGENEWEAVER - DAY 2")
    print("-------------------------")

    for key, value in result.items():
        print(f"{key}: {value}")
