"""Export the four TIGR-AS result tables to a filterable Excel workbook."""
import argparse
import csv
from contextlib import ExitStack
import math
import os
from pathlib import Path
import re
from tempfile import NamedTemporaryFile

try:
    from openpyxl import Workbook
    from openpyxl.cell import WriteOnlyCell
    from openpyxl.styles import Font, PatternFill
    from openpyxl.utils import get_column_letter
except ModuleNotFoundError as exc:
    if exc.name != "openpyxl":
        raise
    Workbook = None


TABLES = ("arrays", "units", "parts", "records")
MAX_ROWS = 1_048_576
MAX_TEXT = 32_767
INTEGER_COLUMNS = {
    "start_1based", "end_1based", "core_start_1based", "core_end_1based",
    "start_0based", "end_0based_exclusive", "length_nt", "unit_index",
    "stem_candidates", "dual_candidates", "stem_selected", "dual_selected",
}
WIDTHS = {"source_file": 44, "fasta_id": 40, "array_id": 28, "unit_id": 38,
          "sequence": 44, "segments_json": 54, "sequence_sha256": 36, "text": 54}
INVALID_XML = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f\ufffe\uffff]")


def text_fits(value):
    if len(value) <= MAX_TEXT // 2:
        return True
    if len(value) > MAX_TEXT:
        return False
    return value.isascii() or len(value.encode("utf-16-le")) <= 2 * MAX_TEXT


def text_chunks(value):
    """Split at Unicode character boundaries within Excel's UTF-16 limit."""
    start = size = 0
    for index, char in enumerate(value):
        width = 2 if ord(char) > 0xFFFF else 1
        if size + width > MAX_TEXT:
            yield value[start:index]
            start, size = index, 0
        size += width
    yield value[start:]


def typed_value(column, value):
    if not value:
        return None
    if INVALID_XML.search(value):
        raise ValueError("contains a character that Excel cannot store")
    if column in INTEGER_COLUMNS or column.endswith("_count"):
        number = int(value)
        # Excel rounds integer cells with more than 15 significant digits.
        return number if abs(number) < 10**15 else value
    if column in {"elapsed_seconds", "score"} or column.endswith("_score"):
        number = float(value)
        if not math.isfinite(number):
            raise ValueError("expected a finite number")
        return number
    return value


def tsv_rows(reader, path):
    try:
        yield from reader
    except (csv.Error, UnicodeError) as exc:
        raise ValueError(f"{path}, near line {reader.line_num + 1}: {exc}") from exc


class TableSheets:
    """Append rows to one or more sheets, repeating headers on overflow."""

    def __init__(self, workbook, name, columns, max_rows):
        self.workbook, self.name, self.columns = workbook, name, columns
        self.max_rows = max_rows
        self.page = 0
        self.sheet = None
        self.new_sheet()

    def new_sheet(self):
        if self.sheet is not None:
            self.finish()
        self.page += 1
        name = self.name if self.page == 1 else f"{self.name}_{self.page}"
        self.sheet = self.workbook.create_sheet(name)
        self.sheet.freeze_panes = "A2"
        header = []
        for index, label in enumerate(self.columns, 1):
            letter = get_column_letter(index)
            self.sheet.column_dimensions[letter].width = min(70, max(12, len(label) + 2, WIDTHS.get(label, 0)))
            cell = WriteOnlyCell(self.sheet, value=label)
            cell.data_type = "s"
            cell.font = Font(bold=True, color="FFFFFF")
            cell.fill = PatternFill("solid", fgColor="24465A")
            header.append(cell)
        self.sheet.append(header)
        self.row = 1

    def next_position(self):
        if self.row >= self.max_rows:
            self.new_sheet()
        return self.sheet.title, self.row + 1

    def append(self, values):
        self.next_position()
        cells = []
        for value in values:
            cell = WriteOnlyCell(self.sheet, value=value)
            if isinstance(value, str):
                cell.data_type = "s"  # Includes formula-looking IDs and Excel error literals.
            cells.append(cell)
        self.sheet.append(cells)
        self.row += 1

    def finish(self):
        self.sheet.auto_filter.ref = f"A1:{get_column_letter(len(self.columns))}{self.row}"
        self.sheet.close()


def export_workbook(input_dir, output, *, max_rows=MAX_ROWS):
    if Workbook is None:
        raise ValueError("Excel export requires openpyxl. Install it with python -m pip install openpyxl")
    if not 2 <= max_rows <= MAX_ROWS:
        raise ValueError(f"max_rows must be between 2 and {MAX_ROWS}")
    input_dir, output = Path(input_dir), Path(output)
    if output.suffix.lower() != ".xlsx":
        raise ValueError("The output filename must end in .xlsx")
    workbook = Workbook(write_only=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=output.parent, suffix=".xlsx", delete=False) as handle:
        temporary = Path(handle.name)
    previous_limit = csv.field_size_limit(2**31 - 1)
    try:
        with ExitStack() as files:
            sources = []
            for name in TABLES:
                path = input_dir / f"{name}.tsv"
                reader = csv.reader(files.enter_context(path.open(encoding="utf-8-sig", newline="")),
                                    delimiter="\t", strict=True)
                rows = tsv_rows(reader, path)
                columns = next(rows, [])
                if not columns or not all(columns) or len(set(columns)) != len(columns):
                    raise ValueError(f"{path}: expected a header with unique nonempty column names")
                if any(INVALID_XML.search(c) for c in columns):
                    raise ValueError(f"{path}: header contains a character that Excel cannot store")
                if len(columns) > 16_384 or not all(text_fits(c) for c in columns):
                    raise ValueError(f"{path}: header exceeds Excel's column or text limit")
                sources.append((path, reader, rows, TableSheets(workbook, name, columns, max_rows)))

            long_text = None
            for path, reader, rows, table in sources:
                for row in rows:
                    if len(row) != len(table.columns):
                        raise ValueError(f"{path}, line {reader.line_num}: expected {len(table.columns)} fields, got {len(row)}")
                    sheet, row_number = table.next_position()
                    values = []
                    for column, raw in zip(table.columns, row):
                        try:
                            value = typed_value(column, raw)
                        except (ValueError, OverflowError) as exc:
                            raise ValueError(f"{path}, line {reader.line_num}, {column}: {exc}") from exc
                        if isinstance(value, str) and not text_fits(value):
                            if long_text is None:
                                long_text = TableSheets(workbook, "long_text", ("sheet", "row", "column", "chunk", "text"), max_rows)
                            first_sheet, first_row = long_text.next_position()
                            for part, chunk in enumerate(text_chunks(value), 1):
                                long_text.append((sheet, row_number, column, part, chunk))
                            value = f"See {first_sheet}!E{first_row} for the complete text"
                        values.append(value)
                    table.append(values)
                table.finish()
            if long_text is not None:
                long_text.finish()
        workbook.save(temporary)
        os.replace(temporary, output)
    finally:
        csv.field_size_limit(previous_limit)
        # A successful save removes streamed worksheet XML. Clean it on failure too.
        for sheet in workbook.worksheets:
            if not sheet.closed:
                sheet.close()
            writer = sheet._writer
            if writer is not None and os.path.isfile(writer.out):
                writer.cleanup()
        workbook.close()
        temporary.unlink(missing_ok=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="TIGR-AS output directory containing the four TSV tables")
    parser.add_argument("--out", required=True, type=Path, help="Destination .xlsx file")
    args = parser.parse_args()
    try:
        export_workbook(args.input, args.out)
    except (OSError, ValueError, csv.Error) as exc:
        parser.exit(1, f"Excel export failed: {exc}\n")
