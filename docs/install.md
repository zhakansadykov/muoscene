# Installing muoscene

This page is for someone who has never used Python. There are three steps: install Python, install muoscene with one command, run the example. It takes about ten minutes, an internet connection and about 0.7 GB of disk. In Russian: [Установка muoscene](install.ru.md).

Commands are typed in a terminal: a window where a line of text is typed and Enter is pressed. On Windows, press the Windows key, type `cmd` and press Enter. On macOS, press Cmd+Space, type `Terminal` and press Enter. A command can be copied from this page and pasted into the terminal.

## 1. Install Python

muoscene works with Python 3.12, 3.13 and 3.14.

**Windows.** Open <https://www.python.org/downloads/> and download what it offers for Windows: the Python install manager, which brings Python 3.14 with it; the Microsoft Store has the same program. Open the downloaded file and choose Install. If it asks about the settings of the computer when it first starts, accept what it proposes. Then open a new terminal and type

```
py --version
```

The answer is a line such as `Python 3.14.2`. If the terminal answers that `py` is not found, close it and open a new one: a terminal opened before Python was installed does not see it. If the answer names a version newer than 3.14, install 3.14 beside it — with the install manager by typing `py install 3.14` once — and type `py -3.14` in place of `py` in every command below.

If Python 3.12, 3.13 or 3.14 was installed earlier with the older installer of python.org, nothing has to be installed: that installer brings the command `py` too, and `py --version` answers the same way.

**macOS.** Open <https://www.python.org/downloads/>, download the macOS installer of Python 3.14 and run it. Then open a new Terminal window and type

```
python3 --version
```

The answer has to name 3.12, 3.13 or 3.14. If it names an older version, type `python3.14` in place of `python3` in every command below.

**Linux.** Python is already there and has to be 3.12, 3.13 or 3.14; `python3 --version` tells, and Ubuntu 24.04 has 3.12. Linux keeps its own Python closed to new packages, so muoscene gets a folder of its own, made once (the first command is that of Ubuntu and Debian):

```
sudo apt install python3-venv
python3 -m venv ~/muoscene-env
```

In every command below, type `~/muoscene-env/bin/python` in place of `python3`.

## 2. Install muoscene

One command. On Windows:

```
py -m pip install https://github.com/zhakansadykov/muoscene/archive/refs/heads/main.zip
```

On macOS, and on Linux with the change named above:

```
python3 -m pip install https://github.com/zhakansadykov/muoscene/archive/refs/heads/main.zip
```

The command downloads muoscene and what it is built on — Mulder, Calzone, NumPy and about two dozen other packages — and takes a few minutes. Its last line begins with `Successfully installed`. If `pip` then adds a line `[notice] A new release of pip is available`, it can be left as it is: muoscene does not need a newer `pip`. To check, type

```
py -m muoscene --version
```

on Windows, or `python3 -m muoscene --version` on macOS and Linux. The answer is `muoscene` and the number of the version.

## 3. Run the example

The examples are not installed with the program: they are in the repository. Download <https://github.com/zhakansadykov/muoscene/archive/refs/heads/main.zip> in the browser — the same address as in step 2 — and unpack it. Inside, in `muoscene-main`, then `examples`, is the folder `open_sky`: two emulsion films under the open sky. Copy this folder to where the work will be kept, for example to Documents.

Open a terminal in the copied folder. On Windows: open the folder in Explorer, click its address bar, type `cmd` and press Enter. On macOS: type `cd` and a space in Terminal, drag the folder into the window and press Enter. On Linux: right-click inside the folder and choose "Open in Terminal".

First check the configuration, which takes a second:

```
py -m muoscene check run.yaml
```

The last line begins with `check passed`. Then compute:

```
py -m muoscene plan run.yaml
```

On macOS and Linux both commands begin with `python3 -m muoscene`. The first run stops for one to five minutes at the line `Computing; the first run builds the flux tables and compiles Mulder's tables.` — the program is working: on Windows it took 1 min 40 s in the checks of the program and almost 5 min on a laptop. Later runs take seconds. The last line names the report:

```
Open the report: C:\Users\name\Documents\open_sky\runs\20270115-101500_open_sky_bcb644ad\report.html
```

The example computes two maps, of muons above 1 GeV and above 0.2 GeV, and the second has no numbers: lines such as `flat       0 of 1324 accepted bins have a number; without: 1324 below the cut-off of the reference flux` are expected. The flux this version takes at the site is the flux at sea level carried up to the site, and it holds no muons below a few tenths of a GeV — 0.284 GeV at 1150 m; the report says so, and the maps hatch those directions. The map above 1 GeV has a number in every direction of the flat film.

## 4. Where the results are

The results are in the folder where the command was typed, under `runs`. Every run makes a new folder there, named by the date, the time, the name of the run and eight characters that stand for its configuration. Nothing is overwritten, and an old run folder can be deleted at any time.

| In the run folder | What it is |
|---|---|
| `report.html` | the report; it opens in a browser with a double click and says where every detector is, where it looks and what it is expected to see; the drawings and the maps are inside the file, so it can be sent alone |
| `figures` | the same drawings and maps as PNG files |
| `maps` | the maps as numbers: NetCDF files (`.nc`), one for each energy threshold |
| `report.md`, `run.json`, `log.txt` | the report as text, the record of the run for programs, and what the terminal showed |
| `config` | a copy of the configuration the run was made from |

A scene of one's own is described in the three `.yaml` files of the folder, edited in any text editor; [Configuration](configuration.md) names every field.

## 5. Where the caches are

The first run of a scene builds tables that later runs read. They are kept outside the folder of the work, in the home folder of the user:

| What | Windows | macOS | Linux | Moved by the variable |
|---|---|---|---|---|
| flux tables of muoscene | `C:\Users\<name>\.cache\muoscene` | `/Users/<name>/.cache/muoscene` | `/home/<name>/.cache/muoscene` | `MUOSCENE_CACHE` |
| physics tables of Mulder | `C:\Users\<name>\.cache\mulder` | `/Users/<name>/.cache/mulder` | `/home/<name>/.cache/mulder` | `MULDER_CACHE` |

After the example they hold 0.8 MB and 12 MB. Both folders can be deleted at any time: the next run builds them again in about a minute. On macOS and Linux a folder whose name begins with a dot is hidden in the file manager. Where the variable `XDG_CACHE_HOME` is set, as on some Linux systems, the cache of muoscene is in `$XDG_CACHE_HOME/muoscene`; the cache of Mulder does not follow that variable. The commands of this page write nowhere else.

On Windows, where the name of the user, and so the home folder, is written in letters other than Latin, muoscene gives Mulder the short names that Windows keeps for these folders and for the temporary folder, such as `C:\Users\9A51~1\.cache\mulder`: they name the same folders. Nothing has to be done for it.

## 6. Updating and removing

To update, remove muoscene and install it again:

```
py -m pip uninstall -y muoscene
py -m pip install https://github.com/zhakansadykov/muoscene/archive/refs/heads/main.zip
```

Two commands are needed until release 0.1.0: the number of the version does not change before it, and `pip` leaves alone a package whose number it already has. To remove muoscene, the first command is enough; the packages it was built on stay, and the two cache folders of step 5 are deleted by hand.

## 7. If something goes wrong

- **`py` or `python3` is not found.** Python is not installed, or the terminal was opened before it was: step 1.
- **`error: externally-managed-environment`.** This Python is kept by the system, as on Linux: make the folder `~/muoscene-env` as in step 1, under Linux, and use its Python.
- **A long error during step 2 that mentions a compiler or `Failed building wheel`.** The Python is older than 3.12 or newer than 3.14: install 3.14.
- **`No module named muoscene`.** Step 2 was given to one Python and this command to another: begin both the same way, `py -m` or `python3 -m`.
- **`muoscene plan` refuses with `Mulder cannot open files under …`.** The home folder has letters other than Latin, and this drive of Windows keeps no short names for it. Make two folders named in Latin letters and give them to Mulder, in cmd:

  ```
  mkdir C:\muoscene\tmp
  setx MULDER_CACHE C:\muoscene\cache
  setx TMP C:\muoscene\tmp
  ```

  then close the terminal and open a new one.
- **`muoscene plan` stops with an error.** Run it again with `--debug` at the end and send what the terminal shows, with `log.txt` of the run folder if there is one, to <https://github.com/zhakansadykov/muoscene/issues>.

## What is checked, and what is not

On every change of the program, `.github/workflows/install.yml` builds the package, installs it with `pip` into a fresh Python 3.14 on Windows (x64), macOS (Apple silicon) and Ubuntu, runs `muoscene check` and `muoscene plan` on a copy of `open_sky` in a folder with Cyrillic letters and a space in its name, and requires a report, a map with numbers and the caches in the places of step 5; a second run moves the caches and the temporary files into a folder named in Cyrillic letters inside the home folder, as for a user whose name is written so. Intel Macs and Windows on ARM have every package ready-made, but no run of that job. The installer of Python, the command `py` and the unpacking of the archive are not run there either: they are checked by a person who follows this page. `pip` installs the newest Mulder and Calzone that muoscene allows (on 4 December 2026, Calzone 1.3.1), while the tests of the program run with the versions its reference numbers were made with (Calzone 1.2.2), and weekly with the newest too; on 4 December 2026 the report of `open_sky` on Windows with Calzone 1.3.1 gave the same numbers as Linux with 1.2.2. Why the page is as it is: [Installation, decisions](notes/install.md).
