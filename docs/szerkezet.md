# Leltár és fejezetszerkezet-javaslat

*Állapot: jóváhagyva (2026-12-11).* Döntések:
- két kötet;
- a könyvben a MATLAB-kódok és -eredmények az elsődlegesek, a Python-változat csak a GitHub-repóban érhető el (a könyv hivatkozik rá);
- az Aspen Plus gyakorlatok a fő fejezetekbe kerülnek (nem függelékbe); amíg nincs futtatott Aspen-modell, az eredmények helyén jelölt helyőrző áll;
- a II. kötet példái vegyipari, folyamatmérnöki adatsorokra épülnek.

## 1. Leltár – meglévő anyagok (Moodle, 2025/26/2)

| Blokk | Anyag | Terjedelem | Kód / adat |
|---|---|---|---|
| Bevezetés | Bevezetés, követelmények (2020/2023/2024), tematika | 27 dia | – |
| Bevezetés | *KTR hierarchikus modellezése* kézirat (Szeifert–Németh) | 275 oldal, 17 fejezet | – |
| Bevezetés | A priori → a posteriori modell beadandó | feladatleírás | – |
| Előadás 1–2 | Modellredukció I–II (soros-reverzibilis reakció, enzimkinetika) | 13 + 12 dia | MATLAB a dián (képként) |
| Előadás 3 | Bioreaktor, Monod/inhibíciós kinetika, linearizálás, stabilitás, ragadozó–zsákmány | 30 dia | – |
| Előadás 3_1 | Nemlineáris dinamika: logisztikus leképezés, bifurkáció, Lorenz-modell | 27 dia | „Matlab programok” dia |
| Előadás 4 | Folytonos rendszerek: mérlegek a fázistérben, Eskong-egyenlet, impulzus-, energiamérleg | 28 dia | – |
| Előadás 5 | Instacionárius hővezetés, hasonlóság, analógia | 15 dia | – |
| Előadás 6–7 | Szemcsemodellek (változó méret, magmodell, kvázihomogén), szemcsehalmaz, populációs mérleg | 12 + 12 dia | – |
| Előadás 8 | Áramlási modellek, tartózkodásiidő-eloszlás, kaszkád, paraméterbecslés | 38 dia | `Adatok.zip` (5 hallgatói .mat – nem kerül a repóba) |
| Előadás 9 | Mikrokeveredés | 32 dia | – |
| Előadás 10–12 | Fluid–fluid anyagátadás (film, penetráció, Danckwerts), kemiszorpció, kétfázisú berendezések tervezése | 16 + 35 + 27 dia | – |
| Előadás 13 | Szilárd–folyadék: oldás–reakció | 20 dia | – |
| Előadás 14 | Gáz–szilárd reaktorok, magmodell speciális esetei | 30 dia | – |
| Előadás 15 | Polimerizációs reaktor, momentumok módszere | 32 dia | Aspen Polymers példa |
| Előadás 16 | Háromfázisú reaktorok | 30 dia | – |
| Gyakorlat | Diszperz rendszerek (jelzőanyag-keveredés) | 23 dia | `jelzoanyagkeveredes_*.m` |
| Gyakorlat | Polimerizációs reaktor – Aspen (PMMA) | 11 + 24 oldal | Aspen `.bkp` (nincs a Moodle-on) |
| Gyakorlat | Katalitikus reaktor – Aspen (metanol, LHHW) | 10 + 34 oldal, Luyben-fejezet | – |
| Gyakorlat | Diszkrét rendszerek: DEM, gáz–szilárd áramlás, CFD-DEM | 14 + 87 + 19 oldal | 12 db `.m` (DEM_alap … dem_4ora, CFD.m) |
| Gyakorlat | Hierarchikus modellezés (áttekintő) | PPTX | – |
| MI-blokk | MI bevezetés, EDA, adatpótlás, regresszió, gradiens, dimenziócsökkentés (PCA/PCR/PLS), osztályozás, klaszterezés, NN, idősorok, RL | 11 diasor, ~600 dia | `EDA.m`, `Regression.m`, `classification*.py`, `regression_nn.py`, desztillációs adatok, CCPP-beadandó |

**Hiányok / megjegyzések**
- A diák nagy része képletet képként vagy hiányosan tartalmaz; a könyvben a levezetéseket teljes egészében ki kell írni.
- Az Aspen-gyakorlatok (PMMA-polimerizáció, metanol-szintézis LHHW-kinetikával) a 20. és 21. fejezetben, a fő szövegben szerepelnek: a modell felépítésének lépései, beállítások, a kérdések. Az Aspen-eredmények helyén addig jelölt helyőrző áll, amíg a `.bkp` fájlokat le nem futtatjuk. Mellettük ugyanarra a rendszerre egyszerűsített MATLAB-modell is készül, amely az elvi viselkedést mutatja.
- Az `Adatok.zip` hallgatói névre szóló mérési fájlokat tartalmaz; a könyvben szintetikus, ugyanilyen szerkezetű adatsort használunk.

## 2. Javasolt szerkezet – két kötet

A teljes anyag kb. 600 dia + 275 oldalas kézirat; egy kötetben 450–550 oldal lenne.
Ezért két kötetet javaslok.

### I. kötet – Kémiai technológiai rendszerek mechanisztikus modellezése

**I. rész – Alapok**
1. Modellezési szemlélet: rendszer, modelltípusok, a priori / a posteriori, hierarchikus modellezés (bevezető diák, kézirat 1–4., hierarchikus PPTX)
2. Mérlegegyenletek: diszkrét és folytonos rendszerek, fázistér, tömeg-, komponens-, impulzus- és energiamérleg (Előadás 4, kézirat 5–6.)
3. **Részletes és redukált modellek** (Előadás 1–2) – *mintafejezet, elkészült*

**II. rész – Dinamika és stabilitás**
4. Bioreaktorok, linearizálás, állapottér, stabilitás, ragadozó–zsákmány (Előadás 3)
5. Nemlineáris dinamika: bifurkáció, káosz, Lorenz-modell (Előadás 3_1)
6. Instacionárius vezetés, hasonlóság, analógia (Előadás 5)

**III. rész – Áramlási modellek**
7. Tartózkodásiidő-eloszlás, tipikus áramlási modellek, paraméterbecslés mérési adatokból (Előadás 8 + beadandó)
8. Mikrokeveredés (Előadás 9)
9. Diszperz rendszerek: jelzőanyag-keveredés szimulációja (Diszperz gyakorlat)

**IV. rész – Szemcsék és diszkrét elemek**
10. Szemcsemodellek: változó méretű szemcse, magmodell, kvázihomogén szemcse (Előadás 6, 14 eleje)
11. Szemcsehalmazok, populációs mérleg (Előadás 7)
12. Diszkrét elem módszer (DEM elmélet + DEM kódok)
13. Gáz–szilárd kétfázisú áramlások, CFD-DEM (gáz–szilárd és CFD-DEM anyag, `CFD.m`)

**V. rész – Többfázisú rendszerek és reaktorok**
14. Fluid–fluid anyagátadás: film-, penetrációs és Danckwerts-elmélet (Előadás 10)
15. Kemiszorpció, kétfilm-elmélet, redukcióhoz vezető esetek (Előadás 11)
16. Kétfázisú berendezések: kevert gáz–folyadék reaktor és buborékoszlop tervezése (Előadás 12)
17. Szilárd–folyadék rendszerek: oldás és reakció (Előadás 13)
18. Gáz–szilárd reaktorok (Előadás 14)
19. Háromfázisú reaktorok (Előadás 16)
20. Polimerizációs reaktor, momentumok módszere (Előadás 15 + polimerizációs gyakorlat; *Aspen Polymers: PMMA-reaktor felépítése és vizsgálata*)
21. Katalitikus csőreaktor, LHHW-kinetika, érzékenységvizsgálat (katalitikus gyakorlat; *Aspen Plus: metanol-szintézis RPlug-reaktorral*)

**Függelékek:** A) a priori → a posteriori modell projekt; B) numerikus módszerek összefoglalója (MATLAB-megoldók).

### II. kötet – Adatvezérelt modellezés és mesterséges intelligencia

Minden fejezet vegyipari, folyamatmérnöki adatsorra épül. Javasolt adatsorok (nyilvánosak, a forrást a könyvben hivatkozzuk):

| Adatsor | Folyamat | Méret, jelleg | Forrás |
|---|---|---|---|
| Debutanizer-kolonna | finomítói desztilláció, butántartalom becslése (soft sensor) | 2394 minta, 7 bemenet | Fortuna et al.: *Soft Sensors for Monitoring and Control of Industrial Processes* (Springer, 2007); a tárgyban már használt `debutanizer_data.txt` |
| Kénvisszanyerő egység (SRU) | savas gáz kezelése, H₂S és SO₂ becslése | 5 bemenet, 2 kimenet | Fortuna et al. (2007) |
| Desztillációs torony | a tárgyban már használt `distillation-tower.csv` | – | MI-blokk anyaga |
| Tennessee Eastman Process (TEP) | vegyipari üzem (reaktor, kondenzátor, sztripper), 20 hibatípus | 52 változó, szimulált, 500 futás hibatípusonként | Rieth et al. (2017), Harvard Dataverse, doi:10.7910/DVN/6C3JR1 (public domain) |
| IndPenSim | 100 m³-es penicillin-fermentáció, 100 sarzs, Raman-spektrumok | idősor, sarzsok | Goldrick et al. (2019), Mendeley Data, doi:10.17632/pdnjz7zz5x.2 |
| 3W | tengeri olajkutak nemkívánatos eseményei | többváltozós idősor, címkézett | Vargas et al. (2019), Petrobras, UCI #540 |
| Kombinált ciklusú erőmű (CCPP) | gázturbinás-gőzturbinás erőmű, villamos teljesítmény becslése a környezeti jellemzőkből | 9568 minta, 4 bemenet | Tüfekci (2014), UCI #294; a tárgy jelenlegi regressziós beadandója (`Train.xlsx`, `Test_fuggetlen.xlsx`) |
| Saját szimuláció | az I. kötet MATLAB-modelljei (CSTR, bioreaktor, csőreaktor) | tetszőleges | – |

1. MI a modellezésben, surrogate modellek, kísérlettervezés – *az I. kötet reaktormodelljeiből generált adatok, surrogate modell*
2. Feltáró adatelemzés (EDA) – *desztillációs torony, debutanizer*
3. Hiányzó adatok, adatelőkészítés – *IndPenSim (ritka offline mérések), TEP mesterségesen hiányossá tett változókkal*
4. Regresszió: lineáris, ridge/lasso, kNN, CART; gradiens módszer – *erőművi (CCPP) teljesítménybecslés, debutanizer és SRU soft sensor*
5. Dimenziócsökkentés: PCA, PCR, PLS – *TEP folyamatfelügyelet (T², SPE), debutanizer PLS*
6. Osztályozás: logisztikus regresszió, SVM, kNN, döntési fa – *TEP hibadiagnosztika, 3W*
7. Klaszterezés: k-means, hierarchikus, DBSCAN – *üzemállapotok azonosítása (TEP), sarzsok csoportosítása (IndPenSim)*
8. Neurális hálók – *dinamikus soft sensor (debutanizer), Raman-alapú koncentrációbecslés (IndPenSim)*
9. Idősorok: ETS, ARIMA – *IndPenSim, 3W*
10. Megerősítéses tanulás – *CSTR hőmérséklet-szabályozása szimulált környezetben (I. kötet modellje)*

Projektek: a meglévő erőművi (CCPP) regressziós beadandó (kidolgozott példaként is szerepel a 4. fejezetben), valamint SRU soft sensor fejlesztése.

## 3. Heti beosztás (14 hét, javaslat)

| Hét | I. kötet | Gyakorlat / beadandó |
|---|---|---|
| 1 | 1. Modellezési szemlélet | – |
| 2 | 2. Mérlegegyenletek | a priori modell |
| 3 | 3. Redukált modellek | – |
| 4 | 4–5. Stabilitás, nemlineáris dinamika | a posteriori modell |
| 5 | 6. Vezetés, hasonlóság | Diszperz rendszerek (MATLAB) |
| 6 | 7. Áramlási modellek | áramlási modell beadandó |
| 7 | 8–9. Mikrokeveredés, diszperz rendszerek | – |
| 8 | 10–11. Szemcsék, populációs mérleg | Polimerizáció (Aspen / saját modell) |
| 9 | 14–15. Anyagátadás, kemiszorpció | – |
| 10 | 16–17. Kétfázisú berendezések, oldás | Katalitikus reaktor |
| 11 | 18–19. Gáz–szilárd, háromfázisú reaktorok | – |
| 12 | 20–21. Polimerizációs és katalitikus reaktor | – |
| 13 | 12–13. DEM, CFD-DEM | DEM beadandó |
| 14 | II. kötet válogatott fejezetei | CCPP regresszió |

A II. kötet az MI-blokk heteit (a mostani Moodle-ban a félév végén) vagy egy külön tárgyat szolgálhat ki.
