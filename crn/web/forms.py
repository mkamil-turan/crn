"""Bildirimsel form alanları ve istekten değer okuma.

Her işlem bir ``Field`` listesi tanımlar; şablon bu listeden formu çizer, ``parse``
gelen isteği tipli değerlere çevirir. Yüklenen dosyalar istek boyunca var olan geçici
klasöre yazılır ve istek bitince silinir.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from werkzeug.utils import secure_filename

Choices = Sequence[Tuple[str, str]]


@dataclass
class Field:
    name: str
    label: str
    kind: str = "text"            # text, textarea, int, float, select, multi, check, file
    default: Any = None
    choices: Choices = ()
    help: str = ""
    required: bool = False
    placeholder: str = ""
    accept: str = ""
    width: int = 12               # Bootstrap sütun genişliği (1-12)
    group: str = ""               # alanları başlıklı kümelere ayırır


@dataclass
class FieldGroup:
    title: str
    fields: List[Field] = field(default_factory=list)


def grouped(fields: Sequence[Field]) -> List[FieldGroup]:
    """Alanları ``group`` adına göre sırayı koruyarak kümeler."""
    groups: List[FieldGroup] = []
    for item in fields:
        if not groups or groups[-1].title != item.group:
            groups.append(FieldGroup(item.group))
        groups[-1].fields.append(item)
    return groups


def pairs(*names: str) -> Choices:
    """Değeri ile etiketi aynı seçenekler."""
    return [(name, name) for name in names]


def _number(kind: str, raw: str, label: str) -> Optional[float | int]:
    raw = raw.strip().replace(",", ".") if kind == "float" else raw.strip()
    if not raw:
        return None
    try:
        return int(raw) if kind == "int" else float(raw)
    except ValueError:
        raise ValueError(f"{label}: sayı bekleniyor, {raw!r} verildi") from None


def parse(fields: Sequence[Field], form: Any, files: Any, folder: Path) -> Dict[str, Any]:
    """İstekteki değerleri okur; dosyaları ``folder`` içine kaydedip yolunu verir.

    Raises:
        ValueError: Zorunlu alan boşsa ya da sayı okunamazsa.
    """
    values: Dict[str, Any] = {}
    for item in fields:
        if item.kind == "check":
            value: Any = form.get(item.name) == "on"
        elif item.kind == "multi":
            value = [v for v in form.getlist(item.name) if v in dict(item.choices)]
        elif item.kind == "file":
            upload = files.get(item.name)
            value = None
            if upload and upload.filename:
                name = secure_filename(upload.filename) or "girdi"
                path = folder / f"{item.name}_{name}"
                upload.save(path)
                value = str(path)
        elif item.kind in ("int", "float"):
            value = _number(item.kind, form.get(item.name, ""), item.label)
        else:
            value = (form.get(item.name) or "").strip()
            if item.kind == "select" and value not in dict(item.choices):
                value = item.default
            value = value or None
        if item.required and value in (None, "", []):
            raise ValueError(f"{item.label} gerekli")
        values[item.name] = value
    return values


def defaults(fields: Sequence[Field]) -> Dict[str, Any]:
    return {item.name: item.default for item in fields}


def described(fields: Sequence[Field], values: Dict[str, Any]) -> List[Tuple[str, str]]:
    """PDF ve sayfa başlığı için doldurulmuş parametrelerin okunur listesi."""
    result = []
    for item in fields:
        value = values.get(item.name)
        if value in (None, "", [], False):
            continue
        if item.kind == "file":
            value = Path(value).name.split("_", 1)[-1]
        elif item.kind == "check":
            value = "evet"
        elif item.kind == "select":
            value = dict(item.choices).get(value, value)
        elif item.kind == "multi":
            value = ", ".join(dict(item.choices).get(v, v) for v in value)
        text = str(value)
        result.append((item.label, text if len(text) <= 300 else text[:300] + " …"))
    return result
