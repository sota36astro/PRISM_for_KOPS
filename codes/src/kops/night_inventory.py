"""Maintain the editable OBJECT inventory and the role column of the nightly obslog."""
import csv
from io import StringIO
from pathlib import Path
from tempfile import NamedTemporaryFile



def replace_text(path, text):
    with NamedTemporaryFile(mode='w', encoding='utf-8', dir=path.parent, delete=False) as stream:
        temp = Path(stream.name)
        try:
            stream.write(text)
            stream.flush()
            temp.replace(path)
        finally:
            temp.unlink(missing_ok=True)


def role_from_name(name):
    name = name.strip().casefold()
    if name.startswith(('he', 'ar', 'ne')):
        return 'lamp'
    if 'dark' in name:
        return 'dark'
    if name.startswith(('hr', 'hd', 'bd', 'feige')):
        return 'standard'
    return 'science'


def sync_obslog_roles(path, resolve):
    """Update by exposure, retaining inventory order, extra columns and ignored rows."""
    if not path.is_file():
        return
    old = path.read_text()
    reader = csv.DictReader(StringIO(old), delimiter='\t')
    fields = [key for key in reader.fieldnames or [] if key != 'settings']
    if not {'filename', 'object', 'status'}.issubset(fields):
        raise ValueError(f'Unrecognized observation log: {path}')
    fields = [key for key in fields if key != 'role']
    fields.insert(fields.index('object') + 1, 'role')
    if 'sha256' in fields:
        fields.remove('sha256')
        fields.append('sha256')
    out = StringIO()
    writer = csv.DictWriter(out, fieldnames=fields, delimiter='\t', lineterminator='\n')
    writer.writeheader()
    for row in reader:
        row.pop('settings', None)  # Older inventories include detector settings.
        row['role'] = resolve(row) if row['status'] == 'raw' and row['object'] else ''
        writer.writerow(row)
    if out.getvalue() != old:
        replace_text(path, out.getvalue())
