# A II. kötet átnézése (módszertan, számítások, vegyipari értelmezés, ábrák)

Az átnézés mind a tíz fejezetre kiterjedt: a szöveg és a feladatok végigolvasása, a példák módszertanának
ellenőrzése, az eredmények javítása („a lehető legjobb eredmény”), a nem vegyipari szemléltető példák cseréje
és új szemléltető ábrák. Az új és módosított számokat független szkript is ellenőrzi
(`ellenorzes/fuggetlen_kotet2.py`: scikit-learn, SciPy LSODA, lineáris egyenletrendszer).

## Hibalista súlyosság szerint

### Magas

| # | Hely | Hiba | Javítás |
|---|------|------|---------|
| M1 | `matlab/k2/ch10/cstr_dinamika.m`, `10_megerosito_tanulas.tex` (10.3. példa) | A Q-tanulás környezete elsőrendű félimplicit Euler-sémával, 0,05 perces lépéssel futott. A pontos (LSODA) megoldáshoz képest a szabályozók hibáját alulbecsülte: P-szabályozó 1,68 a pontos 1,93 helyett, a PI-szabályozónál 24–66 % eltérés. A szabályozók rangsora a numerikus hibától függött. | Másodrendű prediktor–korrektor séma, 0,025 perces lépés; a P- és PI-eredmény a pontos megoldótól 1–2 %-on belül (5,654 / 1,905 / 0,536 a pontos 5,656 / 1,925 / 0,543 mellett). A példa erre külön numerikus tanulságot kapott. |

### Közepes

| # | Hely | Hiba / gyengeség | Javítás |
|---|------|------------------|---------|
| K1 | `10_megerosito_tanulas.tex` 10.3. példa | A Q-tanulásos szabályozó (3,29 K²) rosszabb volt a P-szabályozónál (1,68 K²); a PI-összevetés hiányzott, a P-szabályozó hangolása nem volt indokolva. | Bővített ágens (állapot: hibasáv × mért betáplálási hőmérséklet, 25 akció): 0,157 K²; rácskereséssel, külön zavarássorozaton hangolt PI-szabályozó: 0,536 K². |
| K2 | `04_regresszio.tex` 4.5. példa | A CCPP legjobb modellje a bagging volt (3,44 MW); a szövegben említett boosting nem szerepelt számítással. | Gradiens boosting saját fa-kóddal (200 fa, mélység 6, ν = 0,3), validációs görbével: teszt RMSE 3,106 MW (R² = 0,967); scikit-learn ellenőrzés: 3,104. |
| K3 | `04_regresszio.tex` 4.4. példa | A CV-minimum szerinti ridge (1,32) és LASSO (1,34) mellett a jobb, négyváltozós modell (1,06) csak feladatban szerepelt. | Relaxed LASSO az „egy standard hiba” szabállyal a fő példában: 4 változó, teszt RMSE 1,062; elméleti bekezdés. |
| K4 | `09_idosorok.tex`, `04`, `05`, `08` | A debutanizer soft sensor minden modellje R² ≈ 0,46–0,53 körül maradt (0,128 / 0,125 / 0,119); az ARX-modell csak említés szintjén szerepelt. | Új 9.4. példa: ARX (késleltetett bemenetek + késve érkező analizátormérés): 14 mintás késésnél RMSE 0,067, R² = 0,85; hivatkozás a 4., 5. és 8. fejezetből. |
| K5 | `01_mi_modellezes.tex` 1.1. példa | A surrogate optimuma (S = 9,64) elmaradt a valóditól, a szöveg csak utalt a szekvenciális finomításra. | Új 1.2. példa: szekvenciális finomítás, 5 további szimulációval S = 10,074 (a valódi maximum, ellenőrizve). |
| K6 | `09_idosorok.tex` 9.3. példa | Nem ellenőrzött állítás: „a mért értéket a gázkromatográf ritkán frissíti, köztük interpolálódik”. | Óvatosabb megfogalmazás (a kolonna lassú dinamikája és a jel simítása). |
| K7 | több fejezet | Nem vegyipari szemléltető példák (IQ/életkor, jövedelem, macska–kutya, hitelkérelem, influenza/COVID, vásárlói szegmensek, betegek tünetei, kávézó, sajátarcok, élelmiszer-fogyasztás, kézzel írt számjegyek, helikopter, póker stb.). | Vegyipari, folyamatmérnöki megfelelők (analizátor-kiesés, gyártási tételek minősítése, hibatípusok, szivattyúk riasztásai, közműfogyasztás, spektroszkópia, sarzsok, kristályképek, katalizátorregenerálás stb.); az azonos számpéldák megmaradtak. |

### Alacsony

| # | Hely | Megjegyzés | Javítás |
|---|------|------------|---------|
| A1 | `10_megerosito_tanulas.tex` | A dinamikus programozásra csak a rácsvilág volt példa. | Új 10.2. példa: katalizátorregenerálás ütemezése értékiterációval (kis MDP). |
| A2 | `08_neuralis_halok.tex` 8.2. példa | Nem derült ki, javítana-e a nagyobb háló. | Ellenőrző számítás (30–50 neuron, két réteg): 3,8–3,9 MW; a boosting 3,11-es értékét a háló nem éri el – a szöveg ezt közli. |
| A3 | 1–10. fejezet | Kevés szemléltető ábra (1., 3., 6., 8., 10. fejezet). | 12 új TikZ-ábra és 8 új számított ábra (lásd lent). |
| A4 | `matlab/k2/ch04/cv_regularizalt.m` | A CV-hiba bizonytalansága nem volt elérhető. | Harmadik kimenet: a CV-MSE standard hibája; `'relax'` módszer. |
| A5 | 9.4. példa | A csak bemenetekre épülő modell hibája itt 0,1278, a 4.6. példában 0,1277 (egy tanítómintával kevesebb a közös mintatartomány miatt). | A szöveg 0,128-at ír; a különbség a negyedik jegyben van. |

## Az eredmények változása

| Példa | Korábban | Most |
|-------|----------|------|
| 1.1–1.2: metanolreaktor, szelektivitás az optimumban | 9,64 | 10,07 (valódi maximum) |
| 4.4: desztillációs torony, legjobb teszt RMSE | 1,32 (ridge) | 1,06 (relaxed LASSO, 4 változó) |
| 4.5: CCPP, legjobb teszt RMSE | 3,44 MW (bagging) | 3,11 MW (gradiens boosting) |
| 9.4: debutanizer soft sensor, teszt RMSE (R²) | 0,119 (0,53; neurális háló) | 0,067 (0,85; ARX, 14 mintás mérési késés) |
| 10.3: CSTR-szabályozás, átlagos négyzetes eltérés | Q-tanulás 3,29; P 1,68 K² (pontatlan környezet) | Q-tanulás 0,157; PI 0,536; P 1,905 K² (pontos környezet) |

## Új ábrák

TikZ: surrogate-munkamenet (1.2), adatfelosztás és keresztvalidáció (4.2), a LASSO és a ridge geometriája (4.5),
kétszintű regressziós fa a CCPP adatokra (4.7), a PCA geometriája (5.1), T² és SPE (5.3), keveredési mátrix (6.1),
SVM-margó (6.3), kapcsolási módok (7.2), DBSCAN-fogalmak (7.4), neuron és háló (8.1), aktivációs függvények (8.2).

Számított (MATLAB): szekvenciális finomítás (1.4), konfidenciaellipszisek (1.5), debutanizer-idősorok és
autokorreláció (2.6), hiányzási mechanizmusok (3.1), keresztkorreláció és késleltetés (3.3), boosting (4.9),
ARX (9.4), megtanult stratégia (10.3); módosult a 4.8 és a 10.2 ábra.

## Nem változott, de ellenőrzött

A 2., 3., 5., 6., 7. fejezet számpéldái és a feladatok megoldásai (az Octave- és a Python-kimenet egyezik a könyvvel);
a 8. fejezet hálói (a MATLAB- és a Python-futás közötti, a szövegben jelzett kis eltéréssel).
