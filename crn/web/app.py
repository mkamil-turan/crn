"""crn web arayüzü (Flask + Bootstrap 5.0).

Durumsuz çalışır: oturum, çerez ve oturum açma yoktur. Yüklenen dosyalar istek
süresince geçici klasörde tutulup silinir. Sonuçlar ve indirilebilir dosyalar (PDF dahil)
sunucuda saklanmaz, yanıt sayfasına gömülür.

Çalıştırma::

    crn-web                       # http://127.0.0.1:5000
    crn-web --host 0.0.0.0 --port 8000
    python -m crn.web.app
"""
from __future__ import annotations

import argparse
import tempfile
import threading
import traceback
import warnings
from pathlib import Path
from typing import Any, Dict, Optional

import matplotlib

matplotlib.use("Agg")  # sunucuda pencere açılmaz; pyplot içe aktarılmadan önce seçilmeli

from flask import Flask, abort, render_template, request  # noqa: E402

from crn.web import pdf  # noqa: E402
from crn.web.forms import defaults, described, grouped, parse  # noqa: E402
from crn.web.operations import BY_ID, GROUPS, OPERATIONS, Operation, status  # noqa: E402
from crn.web.result import Download, Result  # noqa: E402

# pyplot ve warnings.catch_warnings süreç genelinde durum tutar; işlemler sırayla çalışır.
_LOCK = threading.Lock()
_ERRORS = (KeyError, ValueError, OSError, RuntimeError, LookupError)


def _menu() -> Dict[str, list]:
    menu: Dict[str, list] = {key: [] for key in GROUPS}
    for op in OPERATIONS:
        menu[op.group].append(op)
    return menu


def _execute(op: Operation, form: Any, files: Any) -> tuple[Dict[str, Any], Optional[Result], Optional[str]]:
    """Formu okur, işlemi çalıştırır, PDF'i üretir; hata metnini ayrıca döndürür."""
    import matplotlib.pyplot as plt
    values: Dict[str, Any] = {key: form.get(key) for key in form}
    with tempfile.TemporaryDirectory(prefix="crn-web-") as folder:
        try:
            values = parse(op.fields, form, files, Path(folder))
            with _LOCK, warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                try:
                    result = op.run(values, Path(folder))
                finally:
                    plt.close("all")
            result.params = described(op.fields, values)
            result.warnings += list(dict.fromkeys(str(w.message) for w in caught))
            try:
                result.pdf = Download(f"crn_{op.id}.pdf", "application/pdf", pdf.render(result))
            except Exception as error:  # PDF düzeni başarısız olsa da sonuç gösterilir
                traceback.print_exc()
                result.warnings.append(f"PDF üretilemedi ({type(error).__name__}); "
                                       "tablolar TSV, grafikler PNG/SVG olarak indirilebilir")
            return values, result, None
        except _ERRORS as error:
            message = error.args[0] if isinstance(error, KeyError) and error.args else error
            return values, None, str(message)
        except Exception as error:  # beklenmeyen hata: sayfa çökmesin, ayrıntı sunucu günlüğüne
            traceback.print_exc()
            return values, None, f"Beklenmeyen hata ({type(error).__name__}): {error}"


def create_app() -> Flask:
    app = Flask(__name__)
    app.config["MAX_CONTENT_LENGTH"] = 512 * 1024 * 1024  # yükleme sınırı: 512 MB

    @app.context_processor
    def inject() -> Dict[str, Any]:
        return {"menu": _menu(), "groups": GROUPS}

    @app.after_request
    def no_store(response):
        # Tarayıcı ve ara sunucular sonuçları önbelleğe yazmasın.
        response.headers["Cache-Control"] = "no-store"
        return response

    @app.get("/")
    def index():
        return render_template("index.html", status=status())

    @app.route("/islem/<op_id>", methods=["GET", "POST"])
    def operation(op_id: str):
        op = BY_ID.get(op_id) or abort(404)
        if request.method == "GET":
            values, result, error = defaults(op.fields), None, None
        else:
            values, result, error = _execute(op, request.form, request.files)
        return render_template("operation.html", op=op, groups_of_fields=grouped(op.fields),
                               values=values, result=result, error=error)

    @app.errorhandler(413)
    def too_large(_):
        return render_template("index.html", status=status(),
                               error="Yüklenen dosya 512 MB sınırını aşıyor"), 413

    return app


def main(argv: Optional[list] = None) -> None:
    parser = argparse.ArgumentParser(prog="crn-web", description="crn web arayüzü")
    parser.add_argument("--host", default="127.0.0.1", help="dinlenecek adres (varsayılan: 127.0.0.1)")
    parser.add_argument("--port", type=int, default=5000, help="kapı (varsayılan: 5000)")
    parser.add_argument("--debug", action="store_true", help="Flask hata ayıklama kipi")
    args = parser.parse_args(argv)
    create_app().run(host=args.host, port=args.port, debug=args.debug, threaded=True)


if __name__ == "__main__":
    main()
