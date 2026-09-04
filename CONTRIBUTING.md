# Contributing to TranslatorY

Thank you for your interest in contributing to **TranslatorY**! We welcome bug reports, feature requests, documentation improvements, and code contributions from the community.

---

## Code of Conduct

By participating in this project, you agree to abide by our [Code of Conduct](CODE_OF_CONDUCT.md). Please maintain a welcoming, respectful, and collaborative environment for everyone.

---

## How Can I Contribute?

### 1. Reporting Bugs

If you discover a bug, unexpected behavior, or an alignment error:
1. Check the [issue tracker](https://github.com/Nicolas-Fernandez/TranslatorY/issues) to ensure the issue has not already been reported.
2. Open a new issue using the **Bug Report** template.
3. Include:
   - Your operating system and Python version (`python --version`).
   - The exact command invoked and relevant log outputs.
   - A minimal reproducible example (e.g., sample FASTA sequences) if possible.

### 2. Suggesting Enhancements

Have an idea for a new feature or external aligner support?
1. Open an issue using the **Feature Request** template.
2. Explain the rationale, scientific use-case, and how it improves the workflow.

### 3. Submitting Pull Requests (Code Contributions)

1. **Fork the repository** on GitHub.
2. **Clone your fork** locally:
   ```bash
   git clone https://github.com/<your-username>/TranslatorY.git
   cd TranslatorY
   ```
3. **Create a topic branch**:
   ```bash
   git checkout -b feat/your-feature-name
   ```
4. **Set up your development environment**:
   ```bash
   conda env create -f environment.yaml
   conda activate translatory
   pip install pytest pytest-cov
   ```
5. **Run the test suite** to ensure everything passes:
   ```bash
   pytest -v tests/
   ```
6. **Implement your changes**:
   - Write clean, readable code following PEP 8 conventions.
   - Add unit or integration tests in `tests/test_translatory.py` covering your changes.
   - Update `CHANGELOG.md` and documentation as appropriate.
7. **Commit your changes**:
   ```bash
   git commit -m "feat: brief description of what was added or fixed"
   ```
8. **Push to your fork and open a Pull Request**:
   - Provide a clear summary of the changes and link to any related issues.
   - Ensure the automated GitHub Actions CI tests pass.

---

## Running Tests

All automated tests are powered by `pytest`. You can run them directly from the repository root:

```bash
# Run all tests with verbose output
pytest -v tests/

# Run tests with code coverage report
pytest -v --cov=translatory --cov-report=term-missing tests/
```

Thank you for helping make TranslatorY better for the research community!
