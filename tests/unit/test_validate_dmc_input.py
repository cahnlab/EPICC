"""
Unit tests for workflow/scripts/validate_dmc_input.py

Tests the validation functions for dmC (direct methylation) inputs:
- validate_modbam: validates modBAM files for MM/ML tags
- validate_bedmethyl: validates bedMethyl file format
"""

import pytest
import gzip
import subprocess
from pathlib import Path
from unittest.mock import patch, MagicMock

# Import the validation functions
import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'workflow', 'scripts'))
from validate_dmc_input import validate_modbam, validate_bedmethyl


class TestValidateBedMethyl:
    """Tests for validate_bedmethyl function."""

    def test_valid_bedmethyl(self, temp_dir, valid_bedmethyl_content):
        """Test validation passes for modkit pileup's 18 columns."""
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(valid_bedmethyl_content)

        is_valid, message = validate_bedmethyl(str(bedmethyl_path))

        assert is_valid is True
        assert "Valid bedMethyl format" in message
        assert "4 lines validated" in message
        assert "3 chromosomes" in message

    def test_bedmethyl_with_header_and_comments(self, temp_dir, bedmethyl_with_header):
        """Test that headers and comments are properly skipped."""
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(bedmethyl_with_header)

        is_valid, message = validate_bedmethyl(str(bedmethyl_path))

        assert is_valid is True
        assert "2 lines validated" in message  # Only data lines counted

    def test_bedmethyl_gzipped(self, temp_dir, valid_bedmethyl_content):
        """Test validation works with gzipped bedMethyl files."""
        bedmethyl_path = temp_dir / "test.bedmethyl.gz"
        with gzip.open(bedmethyl_path, 'wt') as f:
            f.write(valid_bedmethyl_content)

        is_valid, message = validate_bedmethyl(str(bedmethyl_path))

        assert is_valid is True
        assert "Valid bedMethyl format" in message

    def test_bedmethyl_file_not_found(self):
        """Test validation fails for non-existent file."""
        is_valid, message = validate_bedmethyl("/nonexistent/file.bedmethyl")

        assert is_valid is False
        assert "File not found" in message

    @pytest.mark.parametrize("columns", ["", "\t10", "\t10\t75.5"])
    def test_bedmethyl_without_the_counts(self, temp_dir, columns):
        """The conversion needs modkit's counts, columns 12 and 13: a 9- to
        11-column bedMethyl, as ENCODE's, is refused saying so."""
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(f"Chr1\t100\t101\tm\t1000\t+\t100\t101\t255,0,0{columns}\n")
        is_valid, message = validate_bedmethyl(str(bedmethyl_path))
        assert is_valid is False
        assert f"Line 1: {9 + columns.count(chr(9))} columns" in message
        assert "modkit pileup" in message and "columns 12 and 13" in message

    def test_bedmethyl_space_separated_counts(self, temp_dir):
        """modkit pileup --mixed-delim."""
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text("Chr1\t100\t101\tm\t10\t+\t100\t101\t255,0,0\t10 50.00 5 5 0 0 0 0 0\n")
        assert validate_bedmethyl(str(bedmethyl_path))[0] is True

    def test_bedmethyl_starting_on_other_chromosomes(self, temp_dir, sample_chrom_sizes):
        """The first 10,000 lines on a contig the genome lacks: the file is
        read on until one line is on the genome."""
        row = "{}\t100\t101\tm\t10\t+\t100\t101\t255,0,0\t10\t50\t5\t5\t0\t0\t0\t0\t0\n"
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(row.format("contig1") * 10500 + row.format("Chr2"))
        assert validate_bedmethyl(str(bedmethyl_path), sample_chrom_sizes)[0] is True
        bedmethyl_path.write_text(row.format("contig1") * 10500)
        is_valid, message = validate_bedmethyl(str(bedmethyl_path), sample_chrom_sizes)
        assert is_valid is False
        assert "the file has contig1, the genome Chr1" in message

    def test_bedmethyl_invalid_coordinates_non_numeric(self, temp_dir):
        """Test validation fails with non-numeric coordinates."""
        content = "Chr1\tabc\t101\tm\t1000\t+\t100\t101\t255,0,0\t10\t75.5\t5\t5\t0\t0\t0\t0\t0\n"
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(content)

        is_valid, message = validate_bedmethyl(str(bedmethyl_path))

        assert is_valid is False
        assert "Invalid coordinates" in message

    def test_bedmethyl_negative_start(self, temp_dir):
        """Test validation fails with negative start position."""
        content = "Chr1\t-10\t101\tm\t1000\t+\t100\t101\t255,0,0\t10\t75.5\t5\t5\t0\t0\t0\t0\t0\n"
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(content)

        is_valid, message = validate_bedmethyl(str(bedmethyl_path))

        assert is_valid is False
        assert "Start position cannot be negative" in message

    def test_bedmethyl_end_less_than_start(self, temp_dir):
        """Test validation fails when end <= start."""
        content = "Chr1\t200\t100\tm\t1000\t+\t100\t101\t255,0,0\t10\t75.5\t5\t5\t0\t0\t0\t0\t0\n"
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(content)

        is_valid, message = validate_bedmethyl(str(bedmethyl_path))

        assert is_valid is False
        assert "End (100) must be greater than start (200)" in message

    def test_bedmethyl_invalid_strand(self, temp_dir):
        """Test validation fails with invalid strand character."""
        content = "Chr1\t100\t101\tm\t1000\tX\t100\t101\t255,0,0\t10\t75.5\t5\t5\t0\t0\t0\t0\t0\n"
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(content)

        is_valid, message = validate_bedmethyl(str(bedmethyl_path))

        assert is_valid is False
        assert "Invalid strand" in message

    def test_bedmethyl_negative_coverage(self, temp_dir):
        """Test validation fails with negative coverage."""
        content = "Chr1\t100\t101\tm\t1000\t+\t100\t101\t255,0,0\t-5\t75.5\t5\t5\t0\t0\t0\t0\t0\n"
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(content)

        is_valid, message = validate_bedmethyl(str(bedmethyl_path))

        assert is_valid is False
        assert "Coverage cannot be negative" in message

    def test_bedmethyl_invalid_coverage_value(self, temp_dir):
        """Test validation fails with non-numeric coverage."""
        content = "Chr1\t100\t101\tm\t1000\t+\t100\t101\t255,0,0\tabc\t75.5\t5\t5\t0\t0\t0\t0\t0\n"
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(content)

        is_valid, message = validate_bedmethyl(str(bedmethyl_path))

        assert is_valid is False
        assert "Invalid coverage value" in message

    def test_bedmethyl_percent_out_of_range(self, temp_dir):
        """Test validation fails when percent modified > 100."""
        content = "Chr1\t100\t101\tm\t1000\t+\t100\t101\t255,0,0\t10\t150.0\t5\t5\t0\t0\t0\t0\t0\n"
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(content)

        is_valid, message = validate_bedmethyl(str(bedmethyl_path))

        assert is_valid is False
        assert "Percent modified should be 0-100" in message

    def test_bedmethyl_invalid_percent_value(self, temp_dir):
        """Test validation fails with non-numeric percent modified."""
        content = "Chr1\t100\t101\tm\t1000\t+\t100\t101\t255,0,0\t10\tabc\t5\t5\t0\t0\t0\t0\t0\n"
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(content)

        is_valid, message = validate_bedmethyl(str(bedmethyl_path))

        assert is_valid is False
        assert "Invalid percent modified value" in message

    def test_bedmethyl_empty_file(self, temp_dir):
        """Test validation fails for empty file."""
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text("")

        is_valid, message = validate_bedmethyl(str(bedmethyl_path))

        assert is_valid is False
        assert "No valid data lines found" in message

    def test_bedmethyl_only_headers(self, temp_dir):
        """Test validation fails when only headers/comments present."""
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text("track name=methylation\n# Comment line\n")

        is_valid, message = validate_bedmethyl(str(bedmethyl_path))

        assert is_valid is False
        assert "No valid data lines found" in message

    def test_bedmethyl_with_chrom_sizes(self, temp_dir, valid_bedmethyl_content, sample_chrom_sizes):
        """Test validation with chromosome size validation."""
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(valid_bedmethyl_content)

        is_valid, message = validate_bedmethyl(str(bedmethyl_path), sample_chrom_sizes)

        assert is_valid is True
        assert "Valid bedMethyl format" in message

    def test_bedmethyl_position_exceeds_chrom_length(self, temp_dir, sample_chrom_sizes):
        """Test validation fails when position exceeds chromosome length."""
        # Chr1 length is 30427671 in sample_chrom_sizes
        content = "Chr1\t100\t50000000\tm\t1000\t+\t100\t50000000\t255,0,0\t10\t75.5\t5\t5\t0\t0\t0\t0\t0\n"
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(content)

        is_valid, message = validate_bedmethyl(str(bedmethyl_path), sample_chrom_sizes)

        assert is_valid is False
        assert "exceeds chromosome Chr1 length" in message

    def test_bedmethyl_no_matching_chromosomes(self, temp_dir, sample_chrom_sizes):
        """Test validation fails when no chromosomes match reference."""
        content = "chrZ\t100\t101\tm\t1000\t+\t100\t101\t255,0,0\t10\t75.5\t5\t5\t0\t0\t0\t0\t0\n"
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(content)

        is_valid, message = validate_bedmethyl(str(bedmethyl_path), sample_chrom_sizes)

        assert is_valid is False
        assert "No matching chromosomes" in message


class TestValidateModBAM:
    """Tests for validate_modbam function."""

    @patch('subprocess.Popen')
    def test_valid_modbam_with_mm_ml_tags(self, mock_popen, temp_dir, mock_bam_read_with_mm_ml):
        """Test validation passes for modBAM with MM and ML tags."""
        bam_path = temp_dir / "test.bam"
        bam_path.touch()

        # Mock the samtools | head pipeline
        mock_samtools = MagicMock()
        mock_samtools.stdout = MagicMock()
        mock_head = MagicMock()
        mock_head.communicate.return_value = (mock_bam_read_with_mm_ml * 10, "")
        mock_popen.side_effect = [mock_samtools, mock_head]

        is_valid, message = validate_modbam(str(bam_path))

        assert is_valid is True
        assert "Valid modBAM with MM/ML tags" in message

    @patch('subprocess.Popen')
    def test_modbam_without_mm_tag(self, mock_popen, temp_dir, mock_bam_read_without_mm):
        """Test validation fails when MM tag is missing."""
        bam_path = temp_dir / "test.bam"
        bam_path.touch()

        mock_samtools = MagicMock()
        mock_samtools.stdout = MagicMock()
        mock_head = MagicMock()
        mock_head.communicate.return_value = (mock_bam_read_without_mm * 10, "")
        mock_popen.side_effect = [mock_samtools, mock_head]

        is_valid, message = validate_modbam(str(bam_path))

        assert is_valid is False
        assert "No MM (methylation) tags found" in message

    @patch('subprocess.Popen')
    def test_modbam_without_ml_tag(self, mock_popen, temp_dir):
        """Test validation fails when ML tag is missing."""
        bam_path = temp_dir / "test.bam"
        bam_path.touch()

        # Read with MM but no ML tag
        read_with_mm_only = (
            "read001\t0\tChr1\t1000\t60\t100M\t*\t0\t0\t"
            "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\t"
            "*" * 42 + "\t"
            "MM:Z:C+m,10,5,8;\n"
        )

        mock_samtools = MagicMock()
        mock_samtools.stdout = MagicMock()
        mock_head = MagicMock()
        mock_head.communicate.return_value = (read_with_mm_only * 10, "")
        mock_popen.side_effect = [mock_samtools, mock_head]

        is_valid, message = validate_modbam(str(bam_path))

        assert is_valid is False
        assert "No ML (methylation likelihood) tags found" in message

    def test_modbam_file_not_found(self):
        """Test validation fails for non-existent file."""
        is_valid, message = validate_modbam("/nonexistent/file.bam")

        assert is_valid is False
        assert "File not found" in message

    @patch('subprocess.run')
    def test_modbam_empty_file(self, mock_run, temp_dir):
        """Test validation fails for BAM with no reads."""
        bam_path = temp_dir / "test.bam"
        bam_path.touch()

        mock_run.return_value = MagicMock(
            returncode=0,
            stdout="",
            stderr=""
        )

        is_valid, message = validate_modbam(str(bam_path))

        assert is_valid is False
        assert "BAM file contains no reads" in message

    @patch('subprocess.Popen')
    def test_modbam_samtools_error(self, mock_popen, temp_dir):
        """Test validation fails when samtools | head returns empty output."""
        bam_path = temp_dir / "test.bam"
        bam_path.touch()

        mock_samtools = MagicMock()
        mock_samtools.stdout = MagicMock()
        mock_head = MagicMock()
        mock_head.communicate.return_value = ("", "Error: truncated file")
        mock_popen.side_effect = [mock_samtools, mock_head]

        is_valid, message = validate_modbam(str(bam_path))

        assert is_valid is False
        assert "BAM file contains no reads" in message

    @patch('subprocess.Popen')
    def test_modbam_timeout(self, mock_popen, temp_dir):
        """Test validation handles timeout gracefully."""
        bam_path = temp_dir / "test.bam"
        bam_path.touch()

        mock_samtools = MagicMock()
        mock_samtools.stdout = MagicMock()
        mock_head = MagicMock()
        mock_head.communicate.side_effect = subprocess.TimeoutExpired(cmd="head", timeout=120)
        mock_popen.side_effect = [mock_samtools, mock_head]

        is_valid, message = validate_modbam(str(bam_path))

        assert is_valid is False
        assert "Timeout while reading BAM file" in message



class TestValidationMain:
    """Tests for the main() function and CLI behavior."""

    @patch('subprocess.Popen')
    def test_main_modbam_success(self, mock_popen, temp_dir, mock_bam_read_with_mm_ml):
        """Test main function with modBAM input type."""
        bam_path = temp_dir / "test.bam"
        bam_path.touch()

        mock_samtools = MagicMock()
        mock_samtools.stdout = MagicMock()
        mock_head = MagicMock()
        mock_head.communicate.return_value = (mock_bam_read_with_mm_ml * 10, "")
        mock_popen.side_effect = [mock_samtools, mock_head]

        # Import and test main
        import validate_dmc_input
        sys.argv = ['validate_dmc_input.py', 'modBAM', str(bam_path)]

        with pytest.raises(SystemExit) as exc_info:
            validate_dmc_input.main()

        assert exc_info.value.code == 0

    def test_main_bedmethyl_success(self, temp_dir, valid_bedmethyl_content):
        """Test main function with bedMethyl input type."""
        bedmethyl_path = temp_dir / "test.bedmethyl"
        bedmethyl_path.write_text(valid_bedmethyl_content)

        import validate_dmc_input
        sys.argv = ['validate_dmc_input.py', 'bedMethyl', str(bedmethyl_path)]

        with pytest.raises(SystemExit) as exc_info:
            validate_dmc_input.main()

        assert exc_info.value.code == 0

    def test_main_unknown_input_type(self):
        """Test main function with unknown input type."""
        import validate_dmc_input
        sys.argv = ['validate_dmc_input.py', 'unknown', '/tmp/test.file']

        with pytest.raises(SystemExit) as exc_info:
            validate_dmc_input.main()

        assert exc_info.value.code == 1

    def test_main_insufficient_arguments(self):
        """Test main function with too few arguments."""
        import validate_dmc_input
        sys.argv = ['validate_dmc_input.py', 'modBAM']

        with pytest.raises(SystemExit) as exc_info:
            validate_dmc_input.main()

        assert exc_info.value.code == 1
