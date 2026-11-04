"""Display-only Chinese/English adapters; calibration values remain unchanged."""
from __future__ import annotations

import re
from pathlib import Path
import tkinter as tk
from tkinter import ttk, messagebox, filedialog

from matplotlib.text import Text as FigureText
from stm_ui_translations import TRANSLATIONS


class _Dialogs:
    def __init__(self, owner, module):
        self.owner, self.module = owner, module

    def __getattr__(self, name):
        def call(*args, **kwargs):
            args = tuple(self.owner.text(value) if isinstance(value, str) else value for value in args)
            for key in ("title", "message", "detail"):
                if key in kwargs:
                    kwargs[key] = self.owner.text(kwargs[key])
            if "filetypes" in kwargs:
                kwargs["filetypes"] = [(self.owner.text(label), pattern) for label, pattern in kwargs["filetypes"]]
            result = getattr(self.module, name)(*args, **kwargs)
            if self.module is filedialog and result:
                for path in result if isinstance(result, (list, tuple)) else (result,):
                    self.owner.protect_path(path)
            return result
        return call


class UILanguage:
    """Translate labels and separate display variables, never scientific inputs.

    Combo boxes retain their original Chinese identifiers in the application.
    Their display variable maps back to those identifiers only on a user edit.
    Language changes therefore cannot invalidate fits or move the manual center.
    """
    def __init__(self, root):
        self.root, self.language = root, "zh"
        self.on_change = None
        self.records, self.figures = [], []
        self.protected = set()
        self._compile()
        self.messagebox, self.filedialog = _Dialogs(self, messagebox), _Dialogs(self, filedialog)

    def text(self, value):
        if self.language == "zh" or not isinstance(value, str) or value in self.protected:
            return value
        if value in TRANSLATIONS:
            return TRANSLATIONS[value]
        return self.pattern.sub(lambda match: match.group() if match.group() in self.protected
                                else TRANSLATIONS[match.group()], value)

    def _compile(self):
        keys = sorted(self.protected, key=len, reverse=True) + sorted(TRANSLATIONS, key=len, reverse=True)
        self.pattern = re.compile("|".join(re.escape(key) for key in keys))

    def protect_path(self, path):
        # Display the user's filenames verbatim, including inside status/log text.
        if isinstance(path, str) and path.strip():
            self.protected.update((path, Path(path).name))
            self._compile()

    def attach(self, widget=None):
        widget = widget or self.root
        if not getattr(widget, "_stm_language_attached", False):
            widget._stm_language_attached = True
            if not getattr(widget, "_stm_no_translate", False):
                self._attach_widget(widget)
        for child in widget.winfo_children():
            self.attach(child)

    def _attach_widget(self, widget):
        keys = widget.keys()
        record = {"widget": widget, "configure": widget.configure}
        if "text" in keys:
            record["text"] = widget.cget("text")
        if isinstance(widget, (tk.Tk, tk.Toplevel)):
            record["title"] = widget.title()
        if isinstance(widget, ttk.Treeview):
            record["headings"] = {key: widget.heading(key, "text") for key in widget["columns"]}
        is_combo = isinstance(widget, ttk.Combobox)
        if is_combo:
            record["values"] = tuple(widget.cget("values"))
        # Text-entry variables contain user data and must never be translated.
        variable = str(widget.cget("textvariable")) if "textvariable" in keys else ""
        if variable and (is_combo or isinstance(widget, (ttk.Label, ttk.Button, tk.Label))):
            source = tk.StringVar(master=self.root, name=variable)
            display = tk.StringVar(master=self.root)
            record.update(source=source, display=display, updating=False)

            def from_source(*_args):
                if widget.winfo_exists():
                    record["updating"] = True
                    display.set(self.text(source.get()))
                    record["updating"] = False

            token = source.trace_add("write", from_source)
            if is_combo:
                def from_display(*_args):
                    if not record["updating"]:
                        choices = {self.text(value): value for value in record["values"]}
                        selected = choices.get(display.get(), display.get())
                        if source.get() != selected:
                            source.set(selected)
                display.trace_add("write", from_display)
            record["configure"](textvariable=display)
            record["sync"] = from_source
            widget.bind("<Destroy>", lambda event: source.trace_remove("write", token)
                        if event.widget == widget else None, add="+")
            from_source()

        def configure(cnf=None, **kwargs):
            if isinstance(cnf, str):
                return record["configure"](cnf, **kwargs)
            options = dict(cnf or {}, **kwargs)
            for key in ("text", "values"):
                if key in options and key in record:
                    record[key] = options[key]
                    options[key] = ([self.text(value) for value in options[key]]
                                    if key == "values" else self.text(options[key]))
            return record["configure"](**options)
        widget.configure = widget.config = configure
        self.records.append(record)
        widget.bind("<Destroy>", lambda event: self.records.remove(record)
                    if event.widget == widget and record in self.records else None, add="+")
        self._paint(record)

    def _paint(self, record):
        widget = record["widget"]
        if not widget.winfo_exists():
            return
        for key in ("text", "values"):
            if key in record:
                value = record[key]
                record["configure"](**{key: [self.text(item) for item in value] if key == "values" else self.text(value)})
        if "title" in record:
            widget.title(self.text(record["title"]))
        for key, value in record.get("headings", {}).items():
            widget.heading(key, text=self.text(value))
        if "sync" in record:
            record["sync"]()

    def register_figure(self, figure, canvas):
        if any(item[1] is canvas for item in self.figures):
            return
        pair = (figure, canvas)
        self.figures.append(pair)
        widget = canvas.get_tk_widget()
        widget.bind("<Destroy>", lambda event: self.figures.remove(pair)
                    if event.widget == widget and pair in self.figures else None, add="+")
        original = canvas.draw_idle

        def draw_idle(*args, **kwargs):
            self._paint_figure(figure)
            return original(*args, **kwargs)
        canvas.draw_idle = draw_idle
        self._paint_figure(figure)

    def _paint_figure(self, figure):
        for artist in figure.findobj(match=FigureText):
            current = artist.get_text()
            if current != getattr(artist, "_stm_last_translation", None):
                artist._stm_source_text = current
            translated = self.text(artist._stm_source_text)
            artist.set_text(translated)
            artist._stm_last_translation = translated

    def set_language(self, language):
        if language not in {"zh", "en"}:
            raise ValueError("Unsupported UI language")
        self.language = language
        self.attach()
        for record in self.records:
            self._paint(record)
        for figure, canvas in self.figures:
            if canvas.get_tk_widget().winfo_exists():
                self._paint_figure(figure)
                canvas.draw_idle()
        if self.on_change is not None:
            self.on_change(language)
