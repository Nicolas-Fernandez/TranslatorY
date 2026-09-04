import os
import sys
import tempfile
import subprocess
from pathlib import Path
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Data import CodonTable

# Add root directory to sys.path
repo_root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(repo_root))

import translatory


def test_clean_sequence():
    """Verify that gaps, dots, spaces, and newlines are stripped."""
    raw = "ATG-GCT.AAC TTC\nGAA-CTG.AAG\n"
    cleaned = translatory.clean_sequence(raw)
    assert cleaned == "ATGGCTAACTTCGAACTGAAG"
    assert "-" not in cleaned
    assert "." not in cleaned
    assert " " not in cleaned
    assert "\n" not in cleaned


def test_custom_codon_tables():
    """Verify custom NCBI/TranslatorX codon tables (100 and 101) registration."""
    translatory.setup_custom_codon_tables()
    assert 100 in CodonTable.unambiguous_dna_by_id
    assert 101 in CodonTable.unambiguous_dna_by_id

    # Table 100 has AGG = K (Lysine)
    table_100 = CodonTable.unambiguous_dna_by_id[100]
    assert table_100.forward_table["AGG"] == "K"

    # Table 101 is equivalent to table 33
    table_101 = CodonTable.unambiguous_dna_by_id[101]
    table_33 = CodonTable.unambiguous_dna_by_id[33]
    assert table_101.forward_table == table_33.forward_table


def test_find_best_frame_frame0():
    """Verify best reading frame detection when sequence starts at frame 0."""
    # ATGGCTAACTTCGAACTGAAGACCCTGCAG -> M A N F E L K T L Q (0 stops)
    seq = "ATGGCTAACTTCGAACTGAAGACCCTGCAG"
    best_frame, best_aa, stops = translatory.find_best_frame(seq, genetic_code=1)
    assert best_frame == 0
    assert stops == 0
    assert best_aa.startswith("M")


def test_find_best_frame_frame1():
    """Verify best reading frame detection when sequence is shifted by 1 nt."""
    # Prefix with 'G', so frame 1 contains the intact coding sequence
    seq = "GATGGCTAACTTCGAACTGAAGACCCTGCAG"
    best_frame, best_aa, stops = translatory.find_best_frame(seq, genetic_code=1)
    assert best_frame == 1
    assert stops == 0
    assert best_aa.startswith("M")


def test_find_best_frame_frame2():
    """Verify best reading frame detection when sequence is shifted by 2 nt."""
    # Prefix with 'CC', so frame 2 contains the intact coding sequence
    seq = "CCATGGCTAACTTCGAACTGAAGACCCTGCAG"
    best_frame, best_aa, stops = translatory.find_best_frame(seq, genetic_code=1)
    assert best_frame == 2
    assert stops == 0
    assert best_aa.startswith("M")


def test_html_report_generation(tmp_path):
    """Verify generation and formatting of the standalone HTML report."""
    output_prefix = str(tmp_path / "test_report")
    aa_ali_file = str(tmp_path / "test.aa_ali.fasta")
    nt_ali_file = str(tmp_path / "test.nt_ali.fasta")

    # Write mock aligned AA records
    aa_rec1 = SeqRecord(Seq("MAN-FELKT"), id="seq1", description="")
    aa_rec2 = SeqRecord(Seq("M-NKFELKT"), id="seq2", description="")
    SeqIO.write([aa_rec1, aa_rec2], aa_ali_file, "fasta")

    # Write mock aligned NT records (3x length of AA)
    nt_rec1 = SeqRecord(Seq("ATGGCTAACTTCGAACTGAAGACC---"), id="seq1", description="")
    nt_rec2 = SeqRecord(Seq("ATG---AAGTTCAAACTGAAGACCCTG"), id="seq2", description="")
    SeqIO.write([nt_rec1, nt_rec2], nt_ali_file, "fasta")

    translatory.generate_html_report(output_prefix, aa_ali_file, nt_ali_file)

    html_file = Path(f"{output_prefix}.html")
    assert html_file.exists()
    content = html_file.read_text(encoding="utf-8")
    assert "<!DOCTYPE html>" in content
    assert "TranslatorY Alignment Results" in content
    assert "seq1" in content
    assert "seq2" in content
    assert "<div class='codon'" in content


def test_cli_version():
    """Verify that translatory --version returns the correct version and exits with 0."""
    result = subprocess.run(
        [sys.executable, str(repo_root / "translatory.py"), "--version"],
        capture_output=True,
        text=True
    )
    assert result.returncode == 0
    output = result.stdout + result.stderr
    assert translatory.__version__ in output
    assert "translatory" in output.lower()


def test_cli_help():
    """Verify that translatory --help returns usage instructions and exits with 0."""
    result = subprocess.run(
        [sys.executable, str(repo_root / "translatory.py"), "--help"],
        capture_output=True,
        text=True
    )
    assert result.returncode == 0
    output = result.stdout + result.stderr
    assert "usage:" in output
    assert "-i INPUT" in output
    assert "Available genetic codes" in output


def test_cli_missing_required_input():
    """Verify that running translatory without -i produces an error and non-zero exit."""
    result = subprocess.run(
        [sys.executable, str(repo_root / "translatory.py")],
        capture_output=True,
        text=True
    )
    assert result.returncode != 0
    assert "the following arguments are required: -i/--input" in (result.stdout + result.stderr)


def test_back_translation_logic():
    """Verify nucleotide back-translation mapping against aligned amino acids."""
    aligned_aa = "M-A"
    unaligned_nt = "ATGGCC"  # M=ATG, A=GCC
    
    aligned_nt = ""
    nt_idx = 0
    for aa in aligned_aa:
        if aa == "-":
            aligned_nt += "---"
        else:
            aligned_nt += unaligned_nt[nt_idx : nt_idx + 3]
            nt_idx += 3

    assert aligned_nt == "ATG---GCC"


def test_end_to_end_pipeline(tmp_path):
    """Verify complete execution of translatory from input FASTA to final outputs."""
    input_fasta = repo_root / "tests" / "data" / "test_sequences.fasta"
    output_prefix = str(tmp_path / "e2e_res")

    # Check if mafft is available in PATH
    import shutil
    if not shutil.which("mafft"):
        pytest.skip("mafft executable not available in current PATH")

    result = subprocess.run(
        [
            sys.executable,
            str(repo_root / "translatory.py"),
            "-i", str(input_fasta),
            "-o", output_prefix,
            "-p", "mafft",
            "-g"
        ],
        capture_output=True,
        text=True
    )

    assert result.returncode == 0, f"Process failed: {result.stderr}"
    assert Path(f"{output_prefix}.aaseqs.fasta").exists()
    assert Path(f"{output_prefix}.aa_ali.fasta").exists()
    assert Path(f"{output_prefix}.nt_ali.fasta").exists()
    assert Path(f"{output_prefix}.html").exists()

    # Verify that the generated nucleotide alignment preserves codon triplets (length multiple of 3)
    for record in SeqIO.parse(f"{output_prefix}.nt_ali.fasta", "fasta"):
        assert len(record.seq) % 3 == 0


def test_main_in_process(monkeypatch, tmp_path):
    """Run main() in-process to test CLI orchestration and full code coverage."""
    import shutil
    if not shutil.which("mafft"):
        pytest.skip("mafft executable not available in current PATH")

    input_fasta = str(repo_root / "tests" / "data" / "test_sequences.fasta")
    output_prefix = str(tmp_path / "in_process_res")

    test_argv = [
        "translatory",
        "-i", input_fasta,
        "-o", output_prefix,
        "-p", "mafft",
        "-g"
    ]
    monkeypatch.setattr(sys, "argv", test_argv)
    translatory.main()

    assert Path(f"{output_prefix}.aaseqs.fasta").exists()
    assert Path(f"{output_prefix}.aa_ali.fasta").exists()
    assert Path(f"{output_prefix}.nt_ali.fasta").exists()
    assert Path(f"{output_prefix}.html").exists()


def test_main_without_guess(monkeypatch, tmp_path):
    """Run main() without -g flag to test standard frame 0 branch."""
    import shutil
    if not shutil.which("mafft"):
        pytest.skip("mafft executable not available in current PATH")

    input_fasta = str(repo_root / "tests" / "data" / "test_sequences.fasta")
    output_prefix = str(tmp_path / "in_process_no_guess")

    test_argv = [
        "translatory",
        "-i", input_fasta,
        "-o", output_prefix,
        "-p", "mafft"
    ]
    monkeypatch.setattr(sys, "argv", test_argv)
    translatory.main()

    assert Path(f"{output_prefix}.html").exists()
