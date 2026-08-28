"""Build compact contact sheets from rendered QA page images."""

from __future__ import annotations

import math
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
QA = ROOT / "submission" / "human_genomics_v5_2026-08-28" / "QA"


def natural_key(path: Path) -> tuple:
    stem = path.stem
    digits = "".join(char for char in stem if char.isdigit())
    return (stem.rstrip("0123456789"), int(digits) if digits else 0, stem)


def build_contact_sheet(folder: Path, columns: int, thumb_width: int = 360) -> None:
    pages = sorted(
        (path for path in folder.glob("*.png") if path.name != "contact_sheet.png"),
        key=natural_key,
    )
    if not pages:
        raise RuntimeError(f"No PNG pages in {folder}")

    opened = [Image.open(path).convert("RGB") for path in pages]
    thumb_height = max(round(image.height * thumb_width / image.width) for image in opened)
    label_height = 28
    margin = 18
    rows = math.ceil(len(opened) / columns)
    canvas = Image.new(
        "RGB",
        (
            margin + columns * (thumb_width + margin),
            margin + rows * (thumb_height + label_height + margin),
        ),
        "white",
    )
    draw = ImageDraw.Draw(canvas)
    font = ImageFont.load_default()

    for index, (path, image) in enumerate(zip(pages, opened)):
        row, column = divmod(index, columns)
        width = thumb_width
        height = round(image.height * width / image.width)
        thumb = image.resize((width, height), Image.Resampling.LANCZOS)
        x = margin + column * (thumb_width + margin)
        y = margin + row * (thumb_height + label_height + margin)
        canvas.paste(thumb, (x, y))
        draw.rectangle((x - 1, y - 1, x + width, y + height), outline="#9CA3AF", width=1)
        draw.text((x, y + thumb_height + 7), path.stem, fill="#111827", font=font)

    canvas.save(folder / "contact_sheet.png", optimize=True)
    for image in opened:
        image.close()


def main() -> None:
    jobs = {
        "rendered_manuscript": 4,
        "rendered_supp_methods": 3,
        "rendered_cover_letter": 1,
        "rendered_submission_metadata": 2,
        "rendered_main_figures": 2,
        "rendered_supplementary_figures": 2,
    }
    for folder_name, columns in jobs.items():
        build_contact_sheet(QA / folder_name, columns)
    print(f"Built {len(jobs)} QA contact sheets in {QA}")


if __name__ == "__main__":
    main()
