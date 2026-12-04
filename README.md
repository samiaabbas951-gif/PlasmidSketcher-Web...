# PlasmidSketcher integrated starter project

## Start the application
Open this folder in VS Code. In Terminal, run:

    py main.py

(or `python main.py`).

The launcher provides the Member 1 welcome/login/dashboard flow. The demo login accepts any non-empty username and password. This is a class-project demonstration, not secure authentication.

## Modules
- `core/main.py`: Member 2 sequence/feature interface plus Member 3 restriction, GC-window, virtual digest and ORF analysis.
- `visualization/app.py`: Member 4 circular and linear maps.
- `project_tools.py`: Member 4 SQLite save/load and PDF/Excel export tools.
- `database/`, `exports/`, `visualization/`: Member 4 reusable modules.
- `tests/`: Member 3 unit tests.

## Install dependencies
Only the export modules need extra packages:

    py -m pip install -r requirements.txt

Tkinter is included with most standard Windows Python installations.

## Run tests
From this project folder:

    py -m unittest discover -v

## Important integration note
The launcher brings all modules together from one dashboard, but the sequence-analysis window, visualization window, and project database window are still separate windows. The DNA sequence is not automatically synchronized between those windows yet: enter/upload the sequence in the relevant module. The login is a demonstration-only screen.
