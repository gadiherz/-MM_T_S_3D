from __future__ import annotations

from pathlib import Path
import os


def pick_directory(title: str,
                   default: str | os.PathLike | None = None,
                   must_exist: bool = True,
                   env_var: str | None = None) -> str:
    """Pick a directory path.

    Designed to work smoothly in Spyder (Qt) while remaining usable elsewhere.

    Resolution order:
      1) If env_var is provided and set -> use it.
      2) Qt folder dialog (via qtpy) if available.
      3) Text prompt (input()).

    Parameters
    ----------
    title : str
        Dialog/prompt title.
    default : path-like or None
        Used when user cancels the dialog or presses Enter on the prompt.
    must_exist : bool
        If True, require that the returned path exists and is a directory.
    env_var : str or None
        Optional environment variable name to read a directory path from.

    Returns
    -------
    str
        Directory path.
    """

    if env_var:
        v = os.environ.get(env_var)
        if v:
            p = Path(v).expanduser()
            if (not must_exist) or p.is_dir():
                return str(p)

    default_path = Path(default).expanduser() if default else None

    # Qt dialog (Spyder-friendly)
    try:
        from qtpy import QtWidgets

        app = QtWidgets.QApplication.instance()
        # Do NOT create a new QApplication if one is already running (Spyder).
        if app is None:
            app = QtWidgets.QApplication([])

        start_dir = str(default_path.resolve()) if default_path else str(Path.cwd())
        chosen = QtWidgets.QFileDialog.getExistingDirectory(
            None, title, start_dir, QtWidgets.QFileDialog.ShowDirsOnly
        )

        if chosen:
            p = Path(chosen).expanduser()
            if must_exist and not p.is_dir():
                raise NotADirectoryError(str(p))
            return str(p)

        if default_path is not None:
            return str(default_path)

    except Exception:
        # fall through to CLI prompt
        pass

    # Text prompt fallback
    while True:
        suffix = f" [{default_path}]" if default_path else ""
        s = input(f"{title}{suffix}: ").strip()
        if not s and default_path is not None:
            s = str(default_path)
        if not s:
            continue
        p = Path(s).expanduser()
        if must_exist and not p.is_dir():
            print(f"Not a directory: {p}")
            continue
        return str(p)


def pick_file(title: str,
              default: str | os.PathLike | None = None,
              must_exist: bool = True,
              env_var: str | None = None,
              file_filter: str = "Mesh files (*.ply *.stl *.obj *.off *.glb *.gltf);;All files (*)") -> str:
    """Pick a single file path.

    Mirrors :func:`pick_directory` but for files.

    Resolution order:
      1) If env_var is provided and set -> use it.
      2) Qt file dialog (via qtpy) if available.
      3) Text prompt (input()).

    Parameters
    ----------
    title : str
        Dialog/prompt title.
    default : path-like or None
        Pre-selected file or starting directory for the dialog. Used as the
        fallback if the user cancels.
    must_exist : bool
        If True, require that the returned path exists and is a file.
    env_var : str or None
        Optional environment variable name to read a file path from.
    file_filter : str
        Qt-style filter string controlling which files appear in the dialog.
    """

    if env_var:
        v = os.environ.get(env_var)
        if v:
            p = Path(v).expanduser()
            if (not must_exist) or p.is_file():
                return str(p)

    default_path = Path(default).expanduser() if default else None

    # Qt dialog (Spyder-friendly)
    try:
        from qtpy import QtWidgets

        app = QtWidgets.QApplication.instance()
        if app is None:
            app = QtWidgets.QApplication([])

        if default_path is None:
            start = str(Path.cwd())
        elif default_path.is_file():
            start = str(default_path)
        elif default_path.is_dir():
            start = str(default_path)
        else:
            start = str(default_path.parent if default_path.parent.exists() else Path.cwd())

        chosen, _ = QtWidgets.QFileDialog.getOpenFileName(None, title, start, file_filter)

        if chosen:
            p = Path(chosen).expanduser()
            if must_exist and not p.is_file():
                raise FileNotFoundError(str(p))
            return str(p)

        if default_path is not None and (not must_exist or default_path.is_file()):
            return str(default_path)

    except Exception:
        pass

    # Text prompt fallback
    while True:
        suffix = f" [{default_path}]" if default_path else ""
        s = input(f"{title}{suffix}: ").strip()
        if not s and default_path is not None:
            s = str(default_path)
        if not s:
            continue
        p = Path(s).expanduser()
        if must_exist and not p.is_file():
            print(f"Not a file: {p}")
            continue
        return str(p)
