# Karton-Slicer – 3D-Modell in Lasercut-Schichten zerlegen

Zerlegt ein 3D-Modell (STL, OBJ, PLY) in horizontale Schichten und exportiert die
Schnittkonturen pro Kartonbogen als **DXF** und/oder **SVG** – bereit für LightBurn,
InkScape, RDWorks, Trotec JobControl u. a.

Die Schichten werden als **gestapelte Vollformen** geschnitten: Jede Scheibe wird
flach aus Karton ausgeschnitten und übereinander geklebt, bis das komplette Objekt
entsteht.

Mit `--interlock` wird das Modell stattdessen in zwei Familien flacher Platten
zerlegt, die **wie IKEA-Möbel ineinander gesteckt** werden – ohne Kleben für die
Grundstruktur (siehe [Interlock-Modus](#interlock-modus-steckplatten)).

Die englische Original-Dokumentation findest du in [README.md](README.md).

<a id="inhalt"></a>
## Inhalt

- [Funktionsweise](#funktionsweise)
  - [Layering-Modus (`--layer`)](#layering-modus---layer)
  - [Interlocking-Modus (`--interlock`)](#interlocking-modus---interlock)
  - [Unfolding-Modus (`--unfold`)](#unfolding-modus---unfold)
- [Installation](#installation)
- [Nutzung](#nutzung)
  - [Wichtige Parameter](#wichtige-parameter)
  - [Beispiele](#beispiele)
- [Interlock-Modus (Steckplatten)](#interlock-modus-steckplatten)
  - [Interlock-Bögen rekonstruieren](#interlock-bögen-rekonstruieren)
  - [Rekonstruktion als Prüfung](#rekonstruktion-als-prüfung)
  - [Die Rekonstruktion automatisch überprüfen](#die-rekonstruktion-automatisch-überprüfen)
  - [Farbkonvention für Lasersoftware](#farbkonvention-für-lasersoftware)
- [Unfold-Modus (Papercraft-Netze)](#unfold-modus-papercraft-netze)
  - [Layer und Farben für den Laser](#layer-und-farben-für-den-laser)
  - [Rückfalten als Prüfung](#rückfalten-als-prüfung)
- [Hinweise für den Zusammenschnitt](#hinweise-für-den-zusammenschnitt)
- [Übersetzungen (i18n)](#übersetzungen-i18n)
- [Tests](#tests)

<a id="funktionsweise"></a>
## Funktionsweise

Cardboard Slicer hat drei Modi, jeweils mit einem Flag gewählt:

| Modus | Flag | Ergebnis |
| --- | --- | --- |
| Layering | `--layer` | gestapelte horizontale Schichten, über Dübel verklebt (Default, wenn kein Modus-Flag angegeben ist) |
| Interlocking | `--interlock` | zwei Familien ineinander gestecker Platten, durch Nuten zusammengehalten – ohne Kleben |
| Unfolding | `--unfold` | ein Papercraft-Netz mit Falzlinien, wieder gefaltet zu einer hohlen Schale |

Jeder Modus exportiert echte laserfertige Bögen und hat `--reconstruct`
dazu, das aus den exportierten Bögen wieder ein 3D-Modell baut – so kann
man das Ergebnis am Bildschirm prüfen, bevor Karton verbraucht wird. Jede
Untersektion unten zeigt zuerst das Ausgangsmodell und dann, was der Modus
+ `--reconstruct` daraus machen.

<a id="layering-modus---layer"></a>
### Layering-Modus (`--layer`)

![Layering: Ausgangsmodell](docs/images/how-layering-before.png)

![Layering: aus den Bögen rekonstruiert](docs/images/how-layering-after.png)

Quelle: `tests/teardrop-lamp/teardrop-lamp.stl` – erzeugt mit
`--layer --thickness 5 --scale 0.6` und mit `--reconstruct` wieder zusammengesetzt.

Das Modell wird in horizontale Kartonscheiben zerlegt; Passlöcher richten
den Stapel beim Kleben aus, Labels kodieren die Schichtreihenfolge und
verschwinden nach dem Zusammenbau. Die Pipeline im Detail:

1. **Laden** – Mesh via `trimesh` (STL/OBJ/PLY), Warnung bei nicht wasserdichten Modellen.
2. **Schneiden** – pro Schicht ein Schnitt in der Mittenebene (`z_min + (i + 0.5) * Dicke`),
   Ergebnis sind geschlossene Polygone mit Löchern (z. B. Durchbrüche).
3. **Kerf-Kompensation** – optional: Konturen werden um `kerf / 2` nach außen gebuffert,
   Außendimensionen bleiben nach dem Schnitt korrekt.
4. **Nesting** – Shelf-Packen (größte Teile zuerst, mehrere Drehwinkel) plus eine
   Umlagerungsphase: Teile von vollen Bögen werden mit exakter Kontur-Kollision in
   freie Flächen anderer Bögen verschoben – auch in den Hohlraum ringförmiger Teile.
   Gefüllt wird von der Bogen-Oberkante nach unten. Passt ein Teil nicht, bricht das
   Programm mit klarer Meldung ab. Mehrere Packstrategien (unterschiedliche
   Teil-Reihenfolgen und Umlagerungs-Einstellungen) laufen parallel in
   Worker-Prozessen (`--workers`, Standard: alle Kerne minus 2, bis zu
   8 Strategien); das Layout mit den
   wenigsten Bögen gewinnt, bei Gleichstand bleibt die Standard-Strategie – damit
   sind die Ergebnisse reproduzierbar.
5. **Passlöcher** – die Schichten werden automatisch (`--no-holes` schaltet das
   ab) in einem oder mehreren **Segmenten** gebohrt: massive rotationssymmetrische Körper
   (kreisförmige, hohlraumfreie Querschnitte) bekommen einen einzelnen Dübel,
   alles andere – auch hohle rotationssymmetrische Körper, bei denen ein
   einzelner außen liegender Dübel die Schichten aus der Stapel-Ebene kippen
   ließe – ein Lochpaar mit möglichst großem Abstand. Jedes Segment wird von einem zusammenhängenden
   Schichtbereich getragen; wo sich das Modell zu stark ändert (Überhänge,
   schmal werdende Spitze), beginnt das nächste Segment auf der letzten gebohrten
   Schicht des vorherigen – die **Übergangsschicht trägt beide Lochsätze**, damit
   die neuen Dübel im unteren Stapel verankert sind. Die Dübel treten nie auf
   der sichtbaren Oberfläche aus: das erste und letzte Segment enden eine
   Schicht innerhalb der Außenflächen, und jeder Segmentanfang liegt auf dem
   Material der Schicht darunter – die Dübelenden bleiben auch dort in
   Blindlöchern vergraben, wo eine Schicht über die darunterliegende übersteht,
   die Oberfläche des verklebten Modells bleibt komplett lochfrei. Boden- und
   Deckfläche werden von Hand ausgerichtet. Die Konsole gibt jedes
   Segment mit seiner Dübellänge (Segmenthöhe) aus. Schichten, die kein Segment
   abdeckt, werden gemeldet und müssen ausgerichtet geklebt werden.
   `--hole-position` überschreibt die automatische Platzierung mit fester
   Position. Für ein dichteres Packing dürfen Teile auf dem Bogen gedreht
   werden – beim Zusammenbau richten sie sich über die Dowels aus.
6. **Export** – DXF und SVG mit einheitlicher Farbkonvention und Inkscape-Ebenen:
   **Rot = schneiden (`CUT`), Blau = gravieren/markieren (`LABEL`)**, Maße in mm.
   Beschriftungen werden so geplant, dass sie nach dem Zusammenbau **verschwinden**:
   jedes Label sitzt in der Fläche, die die Nachbarschicht verdeckt (Ausweich:
   irgendwo auf der Kontur, mit Hinweis in der Konsole). Das Label der obersten
   Schicht landet standardmäßig auf der verdeckten Unterseite
   (`--top-label underside`): die Schicht wird gespiegelt geschnitten, ihr
   Labeltext endet auf ` u`, und sie muss mit dem Label nach unten geklebt
   werden.
   Mit `--layers` werden nur die gewählten Ebenen exportiert (die Passlöcher
   bleiben an der aus dem Gesamtmodell berechneten Position, damit Nachschnitt-
   Teile auf dieselben Dowels passen); mit `--single-parts` wird jedes Teil als
   eigene nummerierte Datei ohne Bogen geschrieben – fertig für skriptgesteuerte
   Laser-Workflows.

<a id="interlocking-modus---interlock"></a>
### Interlocking-Modus (`--interlock`)

![Interlocking: Ausgangsmodell](docs/images/how-interlocking-before.png)

![Interlocking: aus den Bögen rekonstruiert](docs/images/how-interlocking-after.png)

Quelle: `tests/teardrop-hollow/teardrop_hollow.stl` – erzeugt mit
`--interlock --thickness 5 --scale 0.6` und mit `--reconstruct` wieder zusammengesetzt.

Zwei Familien (meist senkrechter) Platten greifen in gestaffelten
Halbtiefen-Nuten ineinander, die jede Kreuzung komplett ausfüllen – die
Rekonstruktion oben zeigt das Nutengitter, in das das Modell geschnitten
wird. Der Zusammenbau braucht keinen Kleber; Details und
Montageanleitung: [Interlock-Modus](#interlock-modus-steckplatten).

<a id="unfolding-modus---unfold"></a>
### Unfolding-Modus (`--unfold`)

![Unfolding: Ausgangsmodell](docs/images/how-unfolding-before.png)

![Unfolding: aus den Bögen rekonstruiert](docs/images/how-unfolding-after.png)

Quelle: `tests/t-rex/t-rex.stl` (ein 50.000-Dreiecke-Scan) – erzeugt mit
`--unfold` (110 automatische Überlappungs-Schnitte halten die 111 Netze
unter dem 1,0-%-Selbstüberlappungs-Budget) und mit `--reconstruct` wieder
zusammengesetzt.

Ein Low-Poly-Mesh wird geschnitten und zu flachen Netzen entfaltet – mit
Berg-/Tal-Falzlinien, Klebetabs und nummerierten Kanten, wie im
Papercraft. Falzlinien ritzen, Netze ausschneiden, falten und kleben:
heraus kommt eine hohle Schale der Originalform. Details:
[Unfold-Modus](#unfold-modus-papercraft-netze).

Papercraft funktioniert am besten mit einigen hundert Faces (etwa
200-500): größere, leichter schneidbare Teile, weniger Falzlinien und
weniger nummerierte Kanten. Hochauflösende Scans sollten deshalb zuerst
reduziert werden – mit `--reduce-to N` nennst du einfach das Face-Budget
(z. B. `--reduce-to 300`), mit `--reduce-faces PCT` einen Prozentsatz
(ein 50.000-Dreiecke-Scan landet mit rund 0,5 bis 1 % im Bereich
200-500). Erst eigenständig laufen lassen, das Low-Poly-Ergebnis ansehen,
dann in einem Zug die Bögen daraus schneiden mit
`--unfold --reduce-to N` (das reduzierte Mesh liegt neben den Bögen).

<a id="installation"></a>
## Installation


Empfohlen ist eine virtuelle Umgebung (unter Arch/EndeavourOS zwingend, da das
systemweite Python über PEP 668 geschützt ist):

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Danach `python slicer.py …` mit aktivierter Umgebung verwenden. Alternativ
funktionieren auch `pipx`-Setups oder conda – `--break-system-packages` sollte
dagegen nicht verwendet werden.

`--reconstruct` braucht eine Triangulations-Engine, um die Konturen zu einem
3D-Modell zu extrudieren: `mapbox-earcut` (primär) oder `manifold3d`
(Fallback); beide stehen in der `requirements.txt`.

Die Abhängigkeit `ezdxf` wird nur für DXF-Ausgabe/-Eingabe benötigt: Wer nur
SVG-Bögen erzeugt (oder aus SVG-Dateien rekonstruiert), kommt auch ohne sie
aus; bei Nutzung einer DXF-Funktion meldet das Programm, wie sie zu
installieren ist.

<a id="nutzung"></a>
## Nutzung

```bash
python3 slicer.py modell.stl --thickness 2 --format dxf --output-dir out
```

Beide Ausgabeformate in einem Lauf:

```bash
python3 slicer.py modell.stl --thickness 2 --format dxf svg --output-dir out
```

Es entstehen Dateien wie `out/L20+48.dxf`, `out/L20+48.svg`,
`out/L19+35+76.dxf` … – ein Dateipaar pro Kartonbogen, mit bereits
verteilten (genesteten) Teilen. Der Dateiname listet jeden auf diesem Bogen
enthaltenen Schicht auf (`L07.svg` = der Bogen mit nur Schicht 7), so dass
sofort erkennbar ist, welche Schichten auf welchem Bogen geschnitten werden.
Nur bei sehr vollen Bögen, bei denen das Aufzählen aller Schichten den
Dateinamen zu lang für das Dateisystem machen würde, fällt der Name auf
erste und letzte Schicht zurück (z. B. `L13-L75.svg`).

Mit `--reconstruct` wird kein Eingabe-Mesh benötigt – das Werkzeug baut aus
einem Verzeichnis mit exportierten SVG- oder DXF-Bögen wieder ein Modell auf
(siehe [Rekonstruktion als Prüfung](#rekonstruktion-als-prüfung)).

<a id="wichtige-parameter"></a>
### Wichtige Parameter

| Parameter | Bedeutung | Standard |
|---|---|---|
| `--thickness` | Kartondicke = Schichtabstand in mm; im `--reconstruct`-Modus wird sie aus den Label-Z-Höhen abgeleitet und muss nur angegeben werden, wenn die Labels keine Z-Höhe tragen | `2.0` |
| `--format` | `dxf`, `svg` oder beides | `svg` |
| `--output-dir` | Ausgabeverzeichnis | `./out` |
| `--sheet-width` / `--sheet-height` | Bogenmaße in mm | `600 x 400` |
| `--margin` | Abstand zwischen Teilen und zum Rand in mm | `5.0` |
| `--kerf` | Laserstrahlbreite in mm; Konturen werden um die halbe Strahlbreite kompensiert | `0.0` |
| `--scale` | Modell uniform skalieren (Faktor) | – |
| `--height` | Modell auf Zielhöhe in mm skalieren (alternativ zu `--scale`) | – |
| `--label` / `--no-label` | Schichtnummer + Z-Höhe auf jedes Teil schreiben | an |
| `--top-label` | Wo das Label der obersten Schicht landet: `underside` schneidet die oberste Schicht gespiegelt, sodass das Label auf die verdeckte Unterseite graviert wird (mit dem Label nach unten kleben; beide Kartonflächen sollten gleich aussehen), `visible` lässt es nach dem Zusammenbau lesbar, `none` lässt es weg | `underside` |
| `--layers` | Nur diese Ebenen exportieren, z. B. `1,3,7-10` – zum Nachschneiden einzelner Konturen; das Lochmuster wird aus dem Gesamtlauf berechnet, damit Nachschnitt-Teile auf dieselben Dübel passen | alle |
| `--single-parts` | Eine nummerierte Datei pro Teil (`001.svg`, `002.svg` …, enger ViewBox, transparenter Hintergrund) statt genesteter Bögen | aus |
| `--layer` | Layering-Modus explizit anfordern (gestapelte horizontale Schichten); das ist der Default, wenn weder `--interlock` noch `--unfold` angegeben ist; nicht kombinierbar mit `--interlock` oder `--unfold` | aus |
| `--interlock` | Interlock-Modus: zerlegt das Modell in zwei Familien ineinander gesteckter Platten statt in gestapelte Schichten (siehe [Interlock-Modus](#interlock-modus-steckplatten)); nicht kombinierbar mit `--holes`, `--hole-position`, `--layers`, `--reconstruct` und `--top-label`-Werten außer `underside` | aus |
| `--interlock-angle` | Azimut-Winkel zwischen den beiden Plattenfamilien in Grad; 90 = klassisches Kreuz | `90` |
| `--interlock-tilt` | Kippung jeder Plattenfamilie aus der Vertikalen, z. B. `10,-15` | `0,0` |
| `--interlock-spacing` | Ebenen-Abstand pro Familie in mm, z. B. `25` oder `20,30` (zwei Werte = eine pro Familie) | `auto` |
| `--interlock-adaptive` | Adaptive Ebenen-Abstände im Auto-Modus: Ebenen folgen der Oberflächenkrümmung; `FAKTOR` 0..1 mischt Richtung uniformem Raster | aus (bei Angabe ohne Wert: `FAKTOR` 1) |
| `--interlock-joints` | Kreuzungs-Stil: `half` = gestaffelte Halbtiefen-Nuten, die jede Kreuzung komplett füllen (Standard), `through` = klassische Durchgangsnuten mit kleiner Lücke je Kreuzung | `half` |
| `--unfold` | Unfold-Modus: faltet ein Low-Poly-Mesh in ein Papercraft-Netz mit Berg-/Tal-Falzlinien, Klebetabs und Kantennummern statt es in Schichten zu schneiden (siehe [Unfold-Modus](#unfold-modus-papercraft-netze)); nicht kombinierbar mit `--interlock` | aus |
| `--unfold-no-merge` | `--unfold`: jedes Dreieck bleibt eine eigene Facette statt koplanarer Nachbarn zu größeren Teilen zu verschmelzen (exakte Rekonstruktion, viele mehr Falzlinien) | aus |
| `--unfold-no-nest` | `--unfold`: platziert die Netze im einfachen Regal-Layout von links nach rechts statt im echten Nesting (Debug-Hilfe) | aus |
| `--unfold-net-labels` | `--unfold`: druckt den Netznamen (NET 01, NET 02, ...) in jedes Netz; `inside` spiegelt den Text, damit er lesbar ist, wenn das gefaltete Modell von innen betrachtet wird | outside |
| `--unfold-orient-marks` | `--unfold`: fügt jedem Netz eine Orientierungsmarke hinzu (Dreieck plus das Wort AUSSEN), damit die bedruckte Seite nach außen zeigt; `inside` spiegelt die Marke | outside |
| `--unfold-no-leader-lines` | `--unfold`: lässt die Hinweis-Striche weg, die außerhalb der Facette platzierte Nummern mit ihrer Kante verbinden (schmale Facetten ohne Platz innen); im Standard werden die dünnen gravierten Striche gezeichnet | aus |
| `--unfold-max-overlap` | `--unfold`: maximal zulässige Selbstüberlappung in Prozent der jeweiligen Netzfläche; Faltkanten werden in zusätzliche Schnitte umgewandelt, bis jedes Netz darunter bleibt (Standard: 1.0; 0 deaktiviert die Zusatzschnitte) | 1.0 |
| `--unfold-max-overlap-mm` | `--unfold`: absolute Obergrenze für die Netz-Selbstüberlappung in mm²; das effektive Budget pro Netz ist das kleinere von Prozentsatz und dieser Obergrenze, sodass große Netze keine große unschneidbare Doppelfläche verbergen können (Standard: 0; jede Selbstüberschneidung wird in getrennte Netze zerlegt) | 0.0 |
| `--reduce-faces PCT` | Reduziert das Eingabe-Mesh auf PCT Prozent seiner Dreiecke (Low-Poly-Konvertierung, z. B. 10 behält jedes zehnte Dreieck, flache Regionen werden zuerst zusammengefasst) und schreibt `INPUT-<pct>pct.stl` neben die Eingabedatei, sofern nicht `--model`/`--output-dir` umlenken; beachtet `--scale`/`--height`; Wasserdichtheit wird berichtet und gewarnt, wenn die Reduktion die Oberfläche öffnet (nie erzwungen); eigenständig, oder vor `--unfold`, um die Bögen aus dem Low-Poly-Modell zu schneiden; nicht kombinierbar mit `--interlock` oder `--reconstruct` | – |
| `--reduce-to N` | Wie `--reduce-faces`, aber mit absolutem Ziel: reduziert das Mesh auf höchstens N Faces (z. B. 300 für ein Papercraft-Budget) und schreibt `INPUT-<n>f.stl`; nicht mit `--reduce-faces` kombinierbar | – |
| `--reconstruct DIR` | Aus den exportierten SVG- oder DXF-Bögen in DIR wieder ein 3D-Modell aufbauen (Prüfwerkzeug, siehe unten); kein Eingabe-Mesh angeben. Stapel-Bögen werden über ihre Labels gestapelt, Interlock-Bögen werden automatisch erkannt und im Original-Koordinatensystem rekonstruiert. Liegen beide Formate vor, werden die SVG-Dateien verwendet und die DXF-Dateien mit einem Hinweis ignoriert | – |
| `--model FILE` | Ausgabedatei für `--reconstruct`; das Format folgt der Endung: `.stl`, `.obj` oder `.ply`; `--output-dir` verschiebt sie ins Ausgabeverzeichnis | `<DIR>/reconstructed.stl` |
| `--holes` / `--no-holes` | Passlöcher für Ausrichtungs-Dowel (z. B. Holzstäbe 4 mm); Anzahl (1 bei massiven rotationssymmetrischen Körpern, sonst 2) und Positionen werden automatisch in Segmenten gewählt, die den Überhängen des Modells folgen | `ein` |
| `--hole-diameter` | Durchmesser der Passlöcher in mm (dient auch zum Erkennen der Dowel-Löcher bei der Rekonstruktion) | `4.0` |
| `--hole-position` | Manuelle Lochposition(en) in Modellkoordinaten als `x,y` (zwei Positionen mit `;` trennen); negative Koordinaten brauchen die `=`-Form, z. B. `--hole-position=-20,20`; überschreibt die automatische Platzierung | – |
| `--cut-color` | Farbe der Schnittkonturen (`#RRGGBB` oder Name wie `red`) | `red` |
| `--label-color` | Farbe der Beschriftung (`#RRGGBB` oder Name) | `blue` |
| `--workers` | Parallele Worker-Prozesse für die Nesting-Optimierung; `0` = automatisch (alle Kerne minus 2, mindestens 1), `1` = nacheinander | `0` |
| `--lang` | Sprache der Ausgaben: `auto`, `en`, `de` | `auto` |
| `--version` | Version und exakten Codezustand (Git-Commit) anzeigen und beenden | – |

<a id="beispiele"></a>
### Beispiele

Kegel aus 2-mm-Karton, Höhe auf 150 mm skalieren, mit Passlöchern:

```bash
python3 slicer.py kegel.stl --thickness 2 --height 150 --hole-diameter 4
```

Großes Modell auf mehreren 900 × 600-mm-Bögen, ohne Gravur-Beschriftung:

```bash
python3 slicer.py modell.obj --thickness 3 --sheet-width 900 --sheet-height 600 --no-label
```

Mit Kerf-Kompensation für einen 0,2-mm-Laserstrahl und eigenen Farben
(Hex-Werte in Anführungszeichen, da `#` in der Shell einen Kommentar einleitet):

```bash
python3 slicer.py modell.ply --thickness 2 --kerf 0.2 --cut-color '#00FF00' --label-color orange
```

Eine einzelne beschädigte Schicht nachschneiden, als eigene Datei (ohne Nesting):

```bash
python3 slicer.py modell.stl --thickness 5 --layers 12 --single-parts --format svg
```

Jedes Teil als einzelne nummerierte Datei für skriptgesteuerte Laser-Automation
(pro Teil eine Datei pro Format, transparenter SVG-Hintergrund):

```bash
python3 slicer.py modell.stl --thickness 5 --single-parts
```

Das 3D-Modell aus den exportierten Bögen wieder aufbauen, um das Ergebnis zu
prüfen (die Kartondicke wird aus den Label-Höhen abgeleitet):

```bash
python3 slicer.py --reconstruct out --model check.stl
```

Steckmodell aus 4-mm-Karton, Plattenfamilien unter 60 Grad:

```bash
python3 slicer.py modell.stl --thickness 4 --interlock --interlock-angle 60
```

Low-Poly-Hase als Papercraft-Netz, beide Formate:

```bash
python3 slicer.py tests/bunny-lowpoly/bunny-lowpoly.stl --unfold --format svg dxf --output-dir out_unfold
```

<a id="interlock-modus-steckplatten"></a>
## Interlock-Modus (Steckplatten)

![Interlock](docs/images/interlock.png)

Mit `--interlock` wird das Modell nicht in horizontale Schichten geschnitten,
sondern entlang **zweier Familien paralleler Ebenen** (Azimut
`--interlock-angle` dazwischen, jede Familie kann mit `--interlock-tilt` aus
der Vertikalen gekippt werden). Jede Ebene liefert ein flaches Plattenprofil;
wo sich zwei Platten verschiedener Familien kreuzen und beide dort Material
haben, bekommen beide eine passende Nut. Bei einem rechten Kreuzungswinkel
ist die Nut rund `Dicke` breit; bei schrägen Kreuzungen schert der Fußabdruck
der Geg platte durch die Platte, deshalb ist die Öffnung breiter
(`Dicke · (1 + |cos α|) / sin α`, quer über die Materialdicke gemessen) –
deshalb werden Winkel unter 15 Grad abgelehnt. Die Platten werden dann zu
einem selbsttragenden Geflecht zusammengeschoben – das klassische Stecksystem
von Dino-Puzzles und Flatpack-Möbeln.

Zwei Kreuzungs-Stile existieren (`--interlock-joints`):

- **`half` (Standard) – gestaffelte Halbtiefen-Nuten**: Familie A schneidet
  ihre Nut nur durch die untere Hälfte der Kreuzungssäule, Familie B nur
  durch die obere Hälfte – beide Hälften teilen dieselbe Teilungsebene in
  der Mitte der Überlappung beider Platten. Jedes volle Steg der einen
  Platte füllt dann exakt die Nut der anderen: die Kreuzungssäule ist
  komplett gefüllt, mit flachem Flächenkontakt an der Teilungsebene –
  keine leeren Lücken, keine Füllstücke, kein Leim. Die Platten werden
  höhenversetzt montiert (siehe **Montage** unten).
- **`through` – klassische Durchgangsnuten**: beide Platten werden an
  jeder Kreuzung durchtrennt (klassische Kreuznut). Einfach und
  symmetrisch, aber an jeder Kreuzung bleibt eine kleine t × t Lücke.

Wie eine Kreuzung hält, von beiden Richtungen gesehen (jede Platte steht
kantig in der Nut der anderen Platte – bei Halbnuten in der eigenen Hälfte
der Säule):

```
Blick entlang der A-Ebenen:           Blick entlang der B-Ebenen:
(A kantig, B flach)                   (B kantig, A flach)

 ________________________              ________________________
|           __           |            |           __           |
|          |  |          |            |          |  |          |
|          |  |          |            |          |  |          |
|__________|__|__________|            |__________|__|__________|
            ^ A steht                              ^ B steht
              in B's Nut                             in A's Nut
```

- **Platten-Tags statt Schicht-Labels**: Jede Komponente erhält einen Tag
  `A01`, `A02b`, `B03` … (Familie + Ebenennummer, Buchstaben-Suffix für
  mehrere Komponenten auf einer Ebene, z. B. die beiden Wände eines Hohlkörpers).
  Die Tags sind die Labels auf dem Bogen und steuern die Montage – anders als
  im Stapel-Modus bleiben sie am fertigen Modell sichtbar.
- **Montage**: Alle Platten schneiden, die A-Platten in Position lassen,
  dann jede B-Platte **um etwa die halbe Kreuzungs-Überlappung abgesenkt**
  (entlang der Kreuzungslinie – bei rechten Winkeln vertikal) einschieben
  und wieder auf ihre Endposition anheben; die gestaffelten Halbnuten
  greifen ineinander und jede Kreuzung ist gefüllt. Bei unsymmetrischen
  Teilen kann eine Einschiebseite blockiert sein – die andere verwenden.
  Mit `--interlock-joints through` ist kein Versatz nötig: die B-Platten
  werden einzeln in die A-Platten geschoben; die Reihenfolge spielt
  keine Rolle.
- **Ebenen-Abstand**: `--interlock-spacing auto` leitet einen gleichmäßigen
  Abstand aus der Modellgröße ab, damit Nuten sich nicht verschmelzen;
  explizite Werte pro Familie (`25` oder `20,30`) überschreiben das.
  `--interlock-adaptive` verteilt die Ebenen beider Familien entlang der
  Oberflächenkrümmung neu (mit `FAKTOR` zum uniformen Raster hin gemischt).
- **Kreuzungslücke (nur bei Durchgangsnuten)**: Weil beide Platten einer
  Kreuzung eine volle Durchgangsnut tragen, bleibt an jeder Kreuzung eine
  kleine t × t Lücke – bei Steckkonstruktionen aus einem einzigen Material
  normal; wo nötig schließen Dübel oder Leim sie. `half`-Nuten füllen die
  Kreuzung stattdessen – es bleiben nur dünne Spiel- und Kerf-Lücken.
- Nicht schneidbare Reste (winzige Splitter zwischen verschmolzenen Nutbändern)
  werden automatisch mit Konsolen-Hinweis verworfen; jede Kreuzung ist
  garantiert in beiden Platten genutet.

<a id="interlock-bögen-rekonstruieren"></a>
### Interlock-Bögen rekonstruieren

`--reconstruct DIR` funktioniert auch mit Interlock-Exporten – das Werkzeug
erkennt die Interlock-Metadaten in den Dateien automatisch und baut das Modell
in seinem **Original-Koordinatensystem** wieder auf (keine Neu-Ausrichtung
nötig):

```bash
python3 slicer.py modell.stl --thickness 4 --interlock
python3 slicer.py --reconstruct out --model check.stl
```

- Die Dateien tragen alles, was die Rekonstruktion braucht: einen globalen Plan
  (Materialdicke, Familien-Winkel und Kippungen, Modell-Mittelpunkt) plus einen
  Eintrag pro Platte mit Familie, Ebenen-Offset und exakter Bogen-Platzierung.
  Weder Eingabe-Mesh noch CLI-Parameter sind nötig – die Dateien allein sind die
  einzige Quelle. `--thickness` überschreibt weiterhin den gespeicherten Wert
  (ein Hinweis nennt beide).
- Jede Platte wird zurück auf ihre Ebene transformiert und extrudiert; die
  boolesche Vereinigung aller Platten ergibt ein wasserdichtes Mesh.
  Durchgangsnuten lassen kleine Lücken, wo sich die Platten kreuzen – das
  rekonstruierte Volumen ist deshalb etwas kleiner als das Original (gewollt,
  kein Fehler; Halbnuten füllen die Kreuzungen – es bleiben nur Spiel und
  Kerf).
- Funktioniert gleichermaßen mit SVG- und DXF-Dateien sowie mit
  `--single-parts`-Exporten.

`tests/check_interlock_reconstruction.py MODELL` prüft den Round-Trip
end-to-end: Es rechnet den Interlock-Plan unabhängig neu, baut daraus das
erwartete Modell und prüft, dass die Rekonstruktion wasserdicht ist, dessen
Volumen entspricht und im Original-Bounds bleibt. Der GitHub-Actions-Workflow
`.github/workflows/interlock-reconstruct.yml` führt das für alle `tests/`-
Modelle, schräge Winkel, kerf, DXF und Einzelteile aus.

<a id="rekonstruktion-als-prüfung"></a>
### Rekonstruktion als Prüfung

Die geschnittenen Bögen enthalten jede Schichtkontur samt Beschriftung – genug
Information, um das Modell wieder aufzubauen. `--reconstruct DIR` liest alle
`*.svg`-Dateien eines Verzeichnisses (DXF-Dateien werden verwendet, wenn keine
SVGs vorliegen), parst die Schnittkontur und das Label (`L13 z=25.0mm`) jedes
Teils, extrudiert es mit `--thickness` und stapelt das Ergebnis auf der
beschrifteten Z-Höhe:

```bash
python3 slicer.py --reconstruct out --model check.stl
```

- **Export mit eingeschalteten Beschriftungen fahren** (Standard): Teile ohne
  lesbare Beschriftung werden übersprungen und gemeldet. Schichten ohne
  Beschriftung (z. B. eine sehr schmale Spitze) fehlen in der Rekonstruktion.
- **`--thickness` wird aus den Labels abgeleitet.** Die Z-Höhen in den Labels
  unterscheiden sich um eine Kartondicke; die Rekonstruktion nimmt den Median
  dieser Differenzen – `--thickness` ist nur nötig, wenn die Labels keine
  Z-Höhe tragen (z. B. das kurze Ausweich-Label).
- **Die Ausrichtung wird aus den Passlöchern wiederhergestellt.** Schichten
  mit zwei oder mehr Löchern werden exakt platziert: Ein zur Nachbarschicht
  passendes Lochpaar legt Drehung und Position fest, sodass die Rekonstruktion
  das Modell bis auf eine globale Drehung wiedergibt. Ohne Passlöcher lässt
  sich die Schichtdrehung nur näherungsweise aus der Kontur-Überlappung
  benachbarter Schichten bestimmen – das Werkzeug warnt, und das Ergebnis kann
  "verdrillt" aussehen, obwohl jede Querschnittsform korrekt ist. Mit den
  Standard-Passlöchern wird jede gebohrte Schicht exakt platziert; nur
  `--no-holes` erzwingt die Näherung.
- **Die gespiegelte oberste Schicht wird zurückgespiegelt.** Mit
  `--top-label underside` endet das Label der obersten Schicht auf ` u`; die
  Rekonstruktion spiegelt diese Schicht zurück, sodass das Modell dem
  Original-Mesh entspricht.
- Das Ergebnis wird als Ganzes so gedreht, dass die Hauptachse des Grundrisses
  horizontal liegt, damit sich dieser direkt mit dem Original vergleichen lässt.
- Die Konturen sind kerf-kompensiert wie exportiert: für einen 1:1-Vergleich
  mit dem ursprünglichen Mesh den Export mit `--kerf 0` fahren.

Die Konsole gibt die Anzahl rekonstruierter Schichten, fehlende Schichten und
die Bounding-Box des Ergebnisses aus.

<a id="die-rekonstruktion-automatisch-überprüfen"></a>
### Die Rekonstruktion automatisch überprüfen

`tests/check_reconstruction.py ORIGINAL RECONSTRUIERT --thickness T` richtet
die Rekonstruktion am Original-Mesh aus (nur starre Bewegung - eine gespiegelte
Rekonstruktion wird abgelehnt) und prüft, dass die Oberflächenabweichung
flächengewichteter Sample-Punkte innerhalb der Schichtstufen-Grenze bleibt.
Es besteht, wenn sich die Rekonstruktion vom Original ausschließlich durch die
Schichtstufen unterscheidet (`--verbose` gibt die Distanz-Perzentile aus). Die
GitHub-Actions-Workflow `.github/workflows/reconstruct.yml` führt genau das bei
ejedem Push und Pull Request für die Modelle in `tests/` aus: Slicen
(`--kerf 0 --holes`) → `--reconstruct` → Check.

<a id="farbkonvention-für-lasersoftware"></a>
### Farbkonvention für Lasersoftware

Die Zuordnung erfolgt über Farben und funktioniert damit programmunabhängig:

| Farbe | Inhalt | typische Operation |
|---|---|---|
| Rot (`#FF0000`, DXF-Farbe 1) | Schnittkonturen und Passlöcher | Schneiden, volle Leistung |
| Blau (`#0000FF`, DXF-Farbe 5) | Schicht-Beschriftung | Gravur/Markierung, niedrige Leistung |

Die Farben lassen sich per `--cut-color` / `--label-color` anpassen (DXF erhält
automatisch die nächstgelegene Indexfarbe). Beschriftungen werden **in der Fläche
platziert, die die Nachbarschicht verdeckt** – oberhalb der Passlöcher, sofern
diese Fläche die Schriftbreite hergibt – und bleiben dadurch nach dem Zusammenbau
verborgen; passt es nirgends, weicht das Label auf eine freie Stelle der Kontur
aus und die Konsole gibt einen Hinweis aus. Sie werden **adaptiv skaliert**: passt
„L47 z=93.0mm“ nicht ins Teil, wird zuerst
die Schrift verkleinert, dann auf „L47“ bzw. nur die Nummer gekürzt; passt gar nichts
mehr, bleibt das Teil unbeschriftet. Große Teile behalten die 4-mm-Schrift mit
voller Information. Das Label der obersten Schicht wird standardmäßig auf die
verdeckte Unterseite graviert (`--top-label underside`): die Schicht wird
gespiegelt geschnitten (Labeltext endet auf ` u`) und muss mit dem Label nach
unten geklebt werden – beide Kartonflächen sollten gleich aussehen.
`--top-label visible` lässt das Label nach dem Zusammenbau lesbar, `none` lässt
es weg.

Die beiden Passlöcher eines Segments werden mit möglichst großem Abstand
platziert, damit ein stabiler Materialsteg zwischen ihnen bleibt.

#### Farbangaben

Beide Parameter verstehen Hex-Codes (`#RRGGBB`, Raute optional) und einfache Namen:
`red`, `blue`, `green`, `black`, `white`, `yellow`, `cyan`, `magenta`, `orange`.

**Achtung (bash/zsh):** Eine führende Raute leitet in der Shell einen Kommentar ein –
`--cut-color #00FF00` schluckt das Argument („expected one argument“). Deshalb in
Anführungszeichen setzen oder die Raute weglassen:

```bash
python3 slicer.py tests/cone/cone.stl --thickness 2 --height 150 \
    --cut-color '#00FF00' --label-color orange    # korrekt
python3 slicer.py tests/cone/cone.stl --cut-color green --label-color orange  # auch korrekt
python3 slicer.py tests/cone/cone.stl --cut-color #00FF00  # FALLE: bash-Kommentar
```

Für die Zuordnung in der Lasersoftware zwei klar getrennte Farben wählen (z. B. grün
fürs Schneiden und orange fürs Gravur-Layer).

In LightBurn/RDWorks/Trotec & Co. einfach eine Operation auf Rot und eine auf Blau
legen. In Inkscape erscheinen beide zusätzlich als Ebenen „CUT (cut)“ und
„LABEL (engrave)“; Software ohne Ebenen-Unterstützung liest nur die Farben. Für
Textgravur in der Lasersoftware ggf. *Objekt in Pfad* wandeln.

<a id="unfold-modus-papercraft-netze"></a>
## Unfold-Modus (Papercraft-Netze)

Mit `--unfold` wird ein Low-Poly-Mesh in ein faltbares 2D-Netz verwandelt
(Papercraft-/Pepakura-Stil): koplanare Nachbarn werden zu größeren Facetten
verschmolzen, die Facetten mit einem minimalen Satz Schnitte in die Ebene
gefaltet, Falzlinien als **Berg** oder **Tal** markiert, Klebetabs und
passende Kantennummern ergänzt, und die Netze auf die Bögen genestet.
Die Tabs bleiben an ihrer Facette: Der Bogen wird um jeden Tab herum
geschnitten, und die Tab-Basis wird als rot/blau Falzlinie geritzt statt
durchtrennt. Hat ein Klebepaar einen Tab, wird die Paar-Nummer direkt
auf den Tab graviert (Pepakura-Stil) und nur die Partner-Kante trägt
die Nummer; tablose Paare markieren beide Kanten mit derselben Nummer.
Jede Nummer wird in der
eigenen Facette nahe ihrer Kante und parallel zu ihr graviert. Kanten-Nummern
teilen sich eine einheitliche Größe (1,75 mm), damit eine Reihe von Kanten
nie zwischen großen und kleinen Ziffern wechselt, und jede Nummer hält
denselben sichtbaren Abstand zu ihrer Schnittlinie; Nummern auf Tabs
skalieren mit dem Tab. Bei schmalen Facetten
ohne Platz nach innen weicht die Nummer knapp außerhalb der Facette aus
und bevorzugt dabei eine Stelle, die Falzlinien und Nachbarfacetten
frei lässt.

![Unfold](docs/images/unfold.png)

```bash
python3 slicer.py tests/bunny-lowpoly/bunny-lowpoly.stl --unfold --format svg dxf --output-dir out_unfold
```

Das SVG gruppiert die Ausgabe in echte Layer `UNFOLD_CUT`, `UNFOLD_TAB`,
`UNFOLD_FOLD_MTN`, `UNFOLD_FOLD_VAL` und `UNFOLD_TEXT` (in Inkscape
ein-/ausblendbar), damit die Lasersoftware
unterschiedliche Leistungen zuweisen kann (durchtrennen / Falze ritzen) – in
der DXF-Datei erscheinen dieselben Layer unter denselben Namen.
Hinweis zu den `inside`-Modi: gespiegelter DXF-Text nutzt einen
negativen TEXT-Breitenfaktor, den AutoCAD/ODA-Viewer berücksichtigen,
aber nicht jeder schlichte Viewer – prüfe dein Werkzeug oder weiche
auf `outside` aus.

Low-Poly heißt: wasserdichte Meshes mit einigen hundert bis wenigen
Tausend Faces. Die Teile werden geschnitten, die Falze geritzt und die
nummerierten Kanten verklebt. Stark gekrümmte Flächen (Röhren, Kugeln)
lassen sich nicht ohne Selbstüberschneidung des Netzes flach legen –
standardmäßig löst das der Slicer automatisch: Faltkanten werden in
zusätzliche Schnitte umgewandelt, bis jedes Netz unter
`--unfold-max-overlap` bleibt (1 % der jeweiligen Netzfläche; `0`
deaktiviert die Zusatzschnitte) - begrenzt durch die absolute
Obergrenze `--unfold-max-overlap-mm` (Standard 0 mm²: jede
Selbstüberschneidung wird in getrennte Netze zerlegt, sodass keine
doppelten Kantenlinien oder zu kleine Tabs übrig bleiben; höher
stellen, um bei riesigen Netzen kleine Überlappungen zu tolerieren),
damit große Netze
eine große unschneidbare Doppelfläche nicht verbergen können.
Manuelles Übersteuern der automatischen
Schnittausswahl ist geplant (`--unfold-cuts FILE`).

Die Netze werden mit der echten Nesting-Engine gepackt (derselbe
8-Strategien-Packer wie im Layering-Modus), behalten also einen echten
Schnittabstand und wandern auf weitere Bögen, statt sich zu überlappen.
Die Fußabdrücke der Netze behalten keine Löcher, damit kein Netz im
Ausschnitt eines anderen landet. `--unfold-no-nest` fällt auf das einfache Regal-Layout von links nach
rechts zurück (Debug-Hilfe). Für Papercraft etwa 200-500 Faces anpeilen
und vorher mit `--reduce-faces` reduzieren (siehe oben) – bei dieser
Auflösung lassen sich stark gekrümmte Scans deutlich sauberer entfalten.

Jedes Netz trägt seinen Namen (`NET 01`, ...) plus eine
Orientierungsmarke (Dreieck und das Wort AUSSEN) in seiner größten
Facette, damit die Netze auf dem Bogen identifizierbar bleiben und die
bedruckte Seite nach dem Falten eindeutig ist. Beides lässt sich
unabhängig voneinander mit `--unfold-net-labels` /
`--unfold-orient-marks` einstellen (`outside` = lesbar auf dem Bogen,
`inside` = gespiegelt, damit es lesbar ist, wenn das gefaltete Modell
von innen betrachtet wird – die Außenseite bleibt sauber,
`none` = aus). Die Marke überquert nie eine Schnitt- oder Falzlinie
und entfällt, wenn keine Facette Platz bietet.

Alle Beschriftungen teilen sich einen Platzierungs-Durchlauf: Der
Marke-Block wird zuerst platziert, dann die Kantennummern gierig von
der längsten Kante an – alle gegen eine gemeinsame Kollisionsliste,
so dass Beschriftungen niemals überlappen können. Die Schrift schrumpft
in Stufen, aber nie unter 1,5 mm (Lesbarkeitsgrenze für gravierten
Karton). Nummern ohne Platz im Inneren wandern nach außerhalb ihrer
Facette und bekommen einen dünnen gravierten Hinweis-Strich zurück zu
ihrer Kante (`--unfold-no-leader-lines` unterdrückt die Striche); eine
Nummer ohne freien Platz überhaupt bleibt ganz weg vom Bogen – ihr
Klebekanten-Paar steht weiter in der Zusammenbau-Anleitung. Jede
Kantennummer hält zudem 0,2 mm Abstand zu allen Tab-Umrissen (eine über
einen Tab gedruckte Nummer würde vom Tab-Schnitt zerschnitten werden).
Nummern von
Klebepaaren mit Tab werden mit Kerf-sicherem Rand direkt auf den Tab
graviert und schrumpfen dort bis auf eine 1,0-mm-Grenze (Kantennummern
behalten die 1,5-mm-Grenze — auf dem Tab reist die Ziffer mit ihrem
Partner, daher bleibt auch eine kleinere Glyphe eindeutig); sie weichen
nur zur Partner-Kante aus, wenn selbst das keinen Platz auf dem Tab
lässt.

![Netz-Marke mit Orientierungsmerkmal](docs/images/unfold-tag.png)

<a id="zusammenbau-anleitung"></a>
### Zusammenbau-Anleitung

Neben den Bögen schreibt der Unfold-Modus immer `unfold-guide.svg` –
eine druckbare Zusammenbau-Anleitung in A4-Breite mit einer Miniatur
jedes Netzes und der Liste der Klebekanten-Paare. Die Nummer auf einem
Tab klebt auf die Kante mit derselben Nummer (tablose Paare: dieselbe
Nummer markiert beide Kanten): Steht dort
`7 · NET 02 ↔ NET 05`, gehört Tab 7 auf einem der beiden Netze auf die
mit 7 nummerierte Kante auf dem jeweils anderen Netz. Die
Seitenhöhe wächst mit der Anzahl der Netze und Paare, damit ein Browser
oder Inkscape bei Bedarf mehrere Seiten im Maßstab 100 % druckt.

<a id="layer-und-farben-für-den-laser"></a>
### Layer und Farben für den Laser

SVG- und DXF-Export verwenden dieselben fünf benannten Layer, sodass Software
mit Layer-Verständnis (Inkscape, RDWorks, …) und Software, die Vorgänge per
Farbe zuordnet (LightBurn & Co.), dieselbe Struktur sehen:

| Layer | Inhalt | Typische Operation |
|---|---|---|
| `UNFOLD_CUT` (schwarz) | Netzkonturen und Löcher (Falzkanten und Tab-Basen bleiben ungeschnitten – Falze werden stattdessen geritzt; haarfeine entartete Facetten behalten nur die Konturteile, die an einer Falz, einer Tab-Basis oder einem regulären Nachbarn anliegen – ihre freie Kontur, z. B. ein entarteter Lochrand, bleibt geschnitten, damit Konturen geschlossen bleiben) | Schneiden, volle Leistung |
| `UNFOLD_TAB` (grau `#888888`) | Klebelaschen (herum schneiden – sie bleiben an ihrer geritzten Falz-Basis hängen) | Schneiden, volle Leistung |
| `UNFOLD_FOLD_MTN` (rot `#cc0000`) | Bergfalten | Ritzen, geringe Leistung |
| `UNFOLD_FOLD_VAL` (blau `#0066cc`) | Talfalten | Ritzen, geringe Leistung (oder weglassen und von Hand knicken) |
| `UNFOLD_TEXT` (grau `#555555`) | Kantennummern, Netznamen, Orientierungsmerkmale | Gravur, geringe Leistung |

In der Praxis brauchst du nur **drei** Leistungseinstellungen (Schneiden /
Ritzen / Gravur): `UNFOLD_CUT` + `UNFOLD_TAB` und `UNFOLD_FOLD_MTN` +
`UNFOLD_FOLD_VAL` bekommen jeweils dieselbe Operation zugewiesen. Laschen und
Falzlinien sind trotzdem eigene Layer, damit du sie bei Bedarf anders behandeln
kannst (z. B. Talfalten nicht ritzen und nur von Hand knicken, oder einen Layer
abschalten, um ein Teststück zu schneiden). Jede Tab-Basis liegt auf dem
Berg-/Tal-Falz-Layer, sodass die Tabs angebunden herauskommen und sich dort
falten. Im SVG sind die Gruppen echte Layer
(in Inkscape ein-/ausblendbar), im DXF sind es DXF-Layer. Nummern und Marken
teilen sich ein Grau, damit Farb-basierte Software genau einen Gravur-Layer für
allen Text erhält.

Realistisches Material jenseits der synthetischen Meshes: `tests/met-*`
enthält drei Photogrammetrie-Scans, die The Metropolitan Museum of Art
unter CC0 veröffentlicht hat (ein sasanidisches Elefanten-Schachfiguren-
Teil, ein Bogenstein, Carpeaux' Ugolino-Statue; je 100 000 Faces, mit
den üblichen Scan-Artefakten). Der wasserdichte Elefant läuft durch die
komplette Pipeline (`--reduce-to 400 --unfold`, dann `--reconstruct`);
die beiden nicht-wasserdichten Scans werden mit einer sauberen Meldung
abgelehnt, denn das Entfalten braucht ein mannigfaltiges Mesh – solche
Scans vorher reparieren (z. B. mit der Blender-3D-Print-Toolbox oder
„Make Manifold"), bevor sie entfaltet werden.

<a id="rückfalten-als-prüfung"></a>
### Rückfalten als Prüfung

Wie die anderen beiden Modi schreibt der Unfold-Modus
Rekonstruktions-Metadaten (`unfold-meta.json` neben den Bögen).
`--reconstruct` faltet die Netze entlang des Falz-Graphen zurück – der
Frame jeder Facette wird aus der geteilten 3D-Kante und der gespeicherten
Facetten-Normale hergeleitet, das Ergebnis ist also eine unabhängige
Prüfung, dass das Entfalten die Geometrie erhalten hat:

```bash
python3 slicer.py --reconstruct out_unfold      # schreibt reconstructed.stl
```

Gemergte Facetten können auf gekrümmten Flächen leicht über ihre
Ausgleichsebene hinausragen (Bow), und die Rückfaltung integriert diesen
Bow (rund 1,5 mm Drift bei `tests/teardrop-hollow`). `--unfold-no-merge`
lässt jedes Dreieck als eigene Facette und rekonstruiert exakt – um den
Preis deutlich mehr Falzlinien.

<a id="hinweise-für-den-zusammenschnitt"></a>
## Hinweise für den Zusammenschnitt

- **Beschriftung** mit gravieren/schwach schneiden (blaue Layer/Gruppe als eigene
  Ebene in der Lasersoftware mit niedriger Leistung).
- **Passlöcher** werden nur in Schichten geschnitten, in die sie vollständig passen;
  der Rest wird über die gelochten Schichten ausgerichtet und geklebt. Bei sehr
  schlanken Modellen (schmale Spitze) lohnt ein kleinerer `--hole-diameter`.
- Die Schichtform ist der Querschnitt in der **Mitte** jeder Kartondicke; bei stark
  geneigten Flächen entsteht pro Schicht eine kleine Treppenabweichung
  (± Dicke/2 · tan α).
- Modelle sollten **wasserdicht** sein („Make Manifold“/„3D-Print-Toolbox“ in Blender
  oder `trimesh.repair`), sonst können Konturen fehlen.

<a id="übersetzungen-i18n"></a>
## Übersetzungen (i18n)

Die Ausgaben verwenden gettext. Quellsprache ist Englisch; der deutsche Katalog
liegt in `locale/de/LC_MESSAGES/cardboard_slicer.po` (plus kompilierter `.mo`).
Die Sprache wird automatisch aus der Umgebung (`LANGUAGE`/`LC_ALL`/`LANG`)
gewählt oder mit `--lang en|de` erzwungen. Nach Änderungen an der `.po`-Datei den
Katalog neu übersetzen mit:

```bash
msgfmt -o locale/de/LC_MESSAGES/cardboard_slicer.mo locale/de/LC_MESSAGES/cardboard_slicer.po
```

<a id="tests"></a>
## Tests

```bash
python3 tests/cone/make_test_models.py   # erzeugt tests/cone/cone.stl/.obj/.ply und tests/sphere.stl
python3 slicer.py tests/cone/cone.stl --thickness 10 --output-dir out
python3 slicer.py --reconstruct out --model check.stl  # baut das Modell aus den Bögen wieder auf
python3 tests/check_readme_sync.py       # prüft, ob README.md und README-de.md synchron bleiben
python3 tests/check_interlock.py tests/cube/cube.stl --thickness 4   # prüft einen Interlock-Export gegen den neu gerechneten Plan
python3 tests/check_interlock_reconstruction.py tests/cube/cube.stl --thickness 4   # Round-Trip: Interlock-Export -> --reconstruct -> Geometrieprüfung
python3 tests/check_unfold.py tests/t-rex-blocky/t-rex-blocky.stl   # Unfold-Audit + Rückfaltung via --reconstruct
```

Die Kegelscheiben müssen linear um ~3 mm Radius pro Schicht abnehmen (r=30, h=100, t=10).

`tests/teardrop-lamp/` (massives Tropfen-Prototypmodell) und `tests/teardrop-hollow/`
(hohler, auf der Seite liegender Tropfen) enthalten Praxis-Stresstestmodelle für
Packqualität, Nesting-Geschwindigkeit und Passloch-Platzierung; siehe README im
jeweiligen Verzeichnis. `tests/bunny-lowpoly/` ist ein echter 402-Faces-Scan
eines Hasen für den Unfold-Modus, und `tests/t-rex/` ist ein echter gescannter
Low-Poly-T-Rex (50 000 Dreiecke) als schweres Unfold-Benchmark.
`tests/met-*` sind drei 100 000-Faces-Photogrammetrie-Scans des
Metropolitan Museum of Art (CC0) mit realistischen Scan-Artefakten;
`python3 tests/check_realistic.py` fährt die komplette
Reduce/Unfold/Reconstruct-Pipeline darüber (lokal – braucht
fast-simplification).
`python3 tests/make_test_models.py` generiert die synthetischen Modelle,
darunter `tests/t-rex-blocky/`, ein kastiger 364-Faces-T-Rex, der für
tägliche Unfold-Prüfungen schnell genug bleibt.
