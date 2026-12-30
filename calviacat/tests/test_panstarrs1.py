# Licensed with the MIT License, see LICENSE for details

from unittest.mock import patch

import astropy.units as u
from astropy.coordinates import SkyCoord

from ..panstarrs1 import COLUMN_DEFS, PanSTARRS1


def test_fetch_field_preserves_object_ids():
    # MAST labels the scalar object IDs as variable-length 32-bit integer arrays.
    fields = []
    for name, kind in COLUMN_DEFS:
        if name == "objid":
            fields.append(
                '<FIELD ID="objid" name="objID" datatype="int" arraysize="*"/>'
            )
        elif kind == "TEXT":
            fields.append(f'<FIELD ID="{name}" datatype="char" arraysize="*"/>')
        else:
            fields.append(f'<FIELD ID="{name}" datatype="double"/>')

    ids = [147850234112685340, 147850234112685341]
    rows = []
    for objid in ids:
        cells = [
            f"<TD>{objid if name == 'objid' else 0}</TD>" for name, _ in COLUMN_DEFS
        ]
        rows.append("<TR>" + "".join(cells) + "</TR>")

    ps1 = PanSTARRS1(None)
    with patch("calviacat.panstarrs1.requests.get") as get:
        get.return_value.text = (
            '<VOTABLE version="1.0"><RESOURCE><TABLE>'
            + "".join(fields)
            + "<DATA><TABLEDATA>"
            + "".join(rows)
            + "</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>"
        )
        center = SkyCoord(0, 0, unit="deg")
        ps1.fetch_field(center, 1 * u.arcmin)
        stored, _ = ps1.search(center)
        assert sorted(stored) == ids
    ps1.db.close()
