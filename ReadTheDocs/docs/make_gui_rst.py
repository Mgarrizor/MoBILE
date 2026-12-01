"""Write source/gui.rst, the GUI page of the documentation, from the user parts (I to III) of python/GUI.md.

    python ReadTheDocs/docs/make_gui_rst.py      (needs pandoc)

The page keeps its own beginning (installing the package, HEAD below) and takes the rest from the guide: its parts
become sections, without the numbers of the guide (Sphinx numbers them), and its links within the guide become the
titles of the sections they point to. Run it whenever python/GUI.md changes, and commit both.
"""
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GUIDE = ROOT / "python" / "GUI.md"
TARGET = ROOT / "ReadTheDocs" / "docs" / "source" / "gui.rst"
GUIDE_URL = "https://github.com/Mgarrizor/MoBILE/blob/gui/python/GUI.md"

HEAD = """\
.. _gui:

Using the GUI
=============

MoBILE comes with a graphical user interface (GUI) that runs in your web browser, on your own computer. It sets up
a run, runs the real model (it fills in a copy of ``utils/run_MOBILE.sh`` for each run, so every run can also be
repeated from the command line), shows the results on a map, runs sensitivity analyses of the parameters, and
calibrates the model against observations, on your computer or on a cluster.

This page is generated from the user parts of the GUI guide, ``python/GUI.md`` in the repository
(`on GitHub <{url}>`_), whose last part describes the code for developers.

Before you start
----------------

The GUI compiles and runs MoBILE on your computer, so first make sure that

- the :ref:`requirements <software>` are installed: a FORTRAN compiler, ``make`` and netCDF-Fortran
  (``nf-config`` and ``nc-config`` must work in a terminal);
- the ``MOBILE`` :ref:`environmental variable <env_var>` points to your copy of the MoBILE repository.

Installing the package
----------------------

The GUI is part of ``mobile``, a Python package (Python 3.11 or newer). We recommend installing it in
its own virtual environment:

.. code-block:: console

   python3 -m venv ~/mobile-env
   source ~/mobile-env/bin/activate
   pip install $MOBILE/python

``pip`` also installs the Python packages it needs. Check the installation with

.. code-block:: console

   mobile help

and open the GUI with the example bundled with MoBILE, from a folder outside the MoBILE repository:

.. code-block:: console

   mkdir -p ~/mobile-work && cd ~/mobile-work
   mobile gui

Your browser opens the GUI. Press **Apply setup**, then **Run** in tab 3. Run: after a few minutes, a map of
the results over Senegal appears in tab 4. Results. Close the GUI with its **Close GUI** button.

.. note::

   Activate the environment (``source ~/mobile-env/bin/activate``) in every new terminal before
   using ``mobile``.

""".format(url=GUIDE_URL)


def slug(title):
    """The anchor GitHub gives a heading, as the guide's links use it."""
    return re.sub(r"[^\w\- ]", "", title.strip().lower()).replace(" ", "-")


def unnumbered(title):
    """A heading without the guide's numbers: "9.4 Processing steps" -> "Processing steps"; "Part II. The tabs" -> "The tabs"."""
    return re.sub(r"^(Part [IVX]+\.|\d+(\.\d+)*\.?)\s+", "", title.strip())


def user_parts(text):
    """The guide from Part I to the end of Part III, its headings one level down (under the page title) and unnumbered,
    and its links within the guide as the titles of their sections."""
    titles = {slug(m.group(2)): unnumbered(m.group(2)) for m in re.finditer(r"^(#+) (.+)$", text, re.M)}
    developers = text.index("# Part IV.")  # Its sections are not on the page: said as those of the guide
    for m in re.finditer(r"^(#+) (.+)$", text[developers:], re.M):
        titles[slug(m.group(2))] = f"{unnumbered(m.group(2))}, in the part of python/GUI.md for developers"
    part = text[text.index("# Part I."):text.index("# Part IV.")]
    part = re.sub(r"^---\s*$", "", part, flags=re.M)
    part = re.sub(r"^(#+) (.+)$", lambda m: f"#{m.group(1)} {unnumbered(m.group(2))}", part, flags=re.M)

    def link(match):
        words, anchor = match.group(1), match.group(2)
        title = titles.get(anchor)
        if title is None:
            raise SystemExit(f"a link to #{anchor} in the guide has no section")
        # "see [9.8](#98-…)" reads "see The calibration card"; a link with words of its own keeps them
        return f"*{title}*" if re.fullmatch(r"[\d.]+", words) else words
    return re.sub(r"\[([^\]]+)\]\(#([^)]+)\)", link, part)


def main():
    markdown = user_parts(GUIDE.read_text())
    rst = subprocess.run(["pandoc", "--from=gfm", "--to=rst", "--columns=120"], input=markdown, capture_output=True,
                         text=True, check=True).stdout
    TARGET.write_text(HEAD + rst.rstrip() + "\n")
    print(f"Wrote {TARGET}")


if __name__ == "__main__":
    main()
