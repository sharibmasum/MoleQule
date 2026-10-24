# Setup

How to get MoleQule running on your machine.

## 1. Install prerequisites

- [Git](https://git-scm.com/downloads)
- [Python 3](https://www.python.org/downloads/) (3.10+)
- [VS Code](https://code.visualstudio.com/) or another editor

## 2. Clone the repo

```bash
git clone https://github.com/sharibmasum/MoleQule.git
cd MoleQule
```

## 3. Create a virtual environment

```bash
python -m venv .venv
source .venv/bin/activate      # Windows: .venv\Scripts\activate
```

## 4. Install dependencies

```bash
pip install -r requirements.txt
```

## 5. Verify it worked

```bash
python -c "import pyscf, qiskit; print('ok')"
```

If that prints `ok`, you're set up.

## 6. Working on an issue

```bash
git checkout main
git pull
git checkout -b feat/<area>-<thing>     # e.g. feat/chem-hf-h2
# do the work, then:
git add .
git commit -m "Add Hartree-Fock energy for H2"
git push -u origin feat/<area>-<thing>
```

Then open a pull request on GitHub and link the issue it closes.
