"""Make a freshly built LOKI database reproducible and describe it.

usage: python3 -I normalize_db.py <loki.db> "<YYYY-MM-DD HH:MM:SS>" <manifest.tsv>

- replaces the build-time timestamps LOKI stores (source.updated = DATETIME('now'),
  source_file.modified = file mtimes) with the fixed time
- VACUUMs so the file layout depends only on the content
- writes a manifest: row count of every table, the LOKI settings, the source versions/options,
  and the sha256 of the full SQL dump (content hash, independent of page layout)
"""
import hashlib
import sqlite3
import sys

db_path, fixed, manifest = sys.argv[1], sys.argv[2], sys.argv[3]

con = sqlite3.connect(db_path, isolation_level=None)
con.execute("UPDATE source SET updated = ?", (fixed,))
con.execute("UPDATE source_file SET modified = ?", (fixed,))
con.execute("VACUUM")
con.close()

con = sqlite3.connect("file:%s?mode=ro" % db_path, uri=True)
tables = [r[0] for r in con.execute(
    "SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%' ORDER BY name")]
h = hashlib.sha256()
for line in con.iterdump():
    h.update(line.encode("utf-8"))
    h.update(b"\n")
rows = [("section", "key", "value")]
for t in tables:
    rows.append(("table_rows", t, str(con.execute("SELECT COUNT(*) FROM `%s`" % t).fetchone()[0])))
for k, v in con.execute("SELECT setting, value FROM setting ORDER BY setting"):
    rows.append(("setting", k, str(v)))
for name, version, grch, ucschg in con.execute(
        "SELECT source, version, grch, ucschg FROM source ORDER BY source"):
    rows.append(("source", name, "version=%s grch=%s ucschg=%s" % (version, grch, ucschg)))
for name, opt, val in con.execute(
        "SELECT s.source, o.option, o.value FROM source_option o JOIN source s USING (source_id) ORDER BY 1, 2"):
    rows.append(("source_option", "%s.%s" % (name, opt), val))
rows.append(("content", "sql_dump_sha256", h.hexdigest()))
con.close()
with open(manifest, "w") as fh:
    for r in rows:
        fh.write("\t".join(r) + "\n")
