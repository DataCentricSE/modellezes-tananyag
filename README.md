# Modellezés (VEMKFOM458M) – könyvszerű tananyag

A Pannon Egyetem *Modellezés* tárgyának önállóan tanulható jegyzete:
elmélet, kidolgozott példák, megoldott feladatok. A könyvben a **MATLAB**-kódok
és azok eredményei szerepelnek; ugyanezek a gyakorlatok **Python**-notebookként
(Jupyter) ebben a repóban érhetők el, azonos eredményekkel.

## Szerkezet

| Mappa | Tartalom |
|---|---|
| `main.tex` | a könyv fő fájlja (Overleafen is ez a fő dokumentum) |
| `konyv/` | LaTeX forrás (`preambulum.tex`, `fejezetek/`, `abrak/` – az ábrákat a MATLAB-szkriptek készítik, MATLAB-ban futtatva; a CI Octave-val csak ellenőriz, az ábrákat nem írja felül) |
| `python/` | fejezetenként `NN_nev.ipynb` (példák, ábrák) és `NN_nev_exercises.ipynb` (feladatok); a `.py` fájlok a notebookok jupytext-párjai |
| `matlab/chNN/` | fejezetenként `fejezetNN_peldak.m`, `fejezetNN_feladatok.m` és a függvényfájlok |
| `docs/` | tervezési dokumentumok (fejezetszerkezet, leltár) |

A fájlnevek a nyomtatott fejezetszámmal kezdődnek (pl. `03_…` ↔ 3. fejezet).

## Fordítás és futtatás

```bash
pip install -r requirements.txt
cd matlab/ch03 && matlab -batch fejezet03_peldak    # eredmények + ábrák → konyv/abrak (vagy: octave --eval fejezet03_peldak)
cd ../.. && latexmk -pdf main.tex
cd python && jupyter nbconvert --to notebook --execute --inplace 03_redukalt_modellek.ipynb   # Python-változat
```

A notebookot a `.py` párjából lehet újragenerálni: `jupytext --to ipynb python/03_redukalt_modellek.py`.
A könyvben szereplő MATLAB-részletek a szkriptek `% <<név>>` … `% <<név_vege>>` jelölései
közül, a függvények teljes egészükben kerülnek be, így a könyv és a kód nem térhet el egymástól.

Minden push után a GitHub Action lefuttatja a notebookokat és a MATLAB-szkripteket (Octave-val),
lefordítja a könyvet, és a PDF-et artefaktként elérhetővé teszi.

## Állapot

- [x] Leltár a Moodle-anyagokról, fejezetszerkezet-javaslat (`docs/szerkezet.md`)
- [x] Mintafejezet: 3. Részletes és redukált modellek
- [ ] A többi fejezet a jóváhagyott szerkezet szerint

## Források

A tananyag dr. Németh Sándor előadásai, a *Kémiai technológiai rendszerek hierarchikus
modellezése* kézirat (dr. Szeifert Ferenc, dr. Németh Sándor) és a gyakorlati blokkok
anyagai alapján készül. Az eredeti fájlok nem részei a repónak.
