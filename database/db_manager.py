import sqlite3
import json
from pathlib import Path
import os

# Keep the database outside the PyInstaller bundle so it remains writable
# and is shared by the main application and its separately packaged modules.
DATA_DIR = Path(os.environ.get("APPDATA", str(Path.home()))) / "PlasmidSketcher"
DATA_DIR.mkdir(parents=True, exist_ok=True)
DB_PATH = DATA_DIR / "plasmids.db"


def get_connection():
    connection = sqlite3.connect(DB_PATH)

    connection.execute("""
        CREATE TABLE IF NOT EXISTS projects (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            name TEXT NOT NULL,
            sequence TEXT NOT NULL,
            features TEXT NOT NULL DEFAULT '[]'
        )
    """)

    connection.commit()
    return connection


def save_project(name, sequence, features=None):
    features_json = json.dumps(features or [])

    with get_connection() as connection:
        cursor = connection.execute(
            """
            INSERT INTO projects (name, sequence, features)
            VALUES (?, ?, ?)
            """,
            (name, sequence, features_json)
        )
        return cursor.lastrowid


def load_project(project_id):
    with get_connection() as connection:
        row = connection.execute(
            """
            SELECT id, name, sequence, features
            FROM projects WHERE id = ?
            """,
            (project_id,)
        ).fetchone()

    if row is None:
        return None

    return {
        "id": row[0],
        "name": row[1],
        "sequence": row[2],
        "features": json.loads(row[3])
    }


def list_projects():
    with get_connection() as connection:
        rows = connection.execute(
            "SELECT id, name, sequence FROM projects ORDER BY id DESC"
        ).fetchall()

    return [
        {
            "id": row[0],
            "name": row[1],
            "sequence_length": len(row[2])
        }
        for row in rows
    ]