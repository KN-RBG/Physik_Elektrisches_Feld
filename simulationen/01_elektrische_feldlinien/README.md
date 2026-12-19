# 01 Elektrische Feldlinien

Physikalische Modell-Simulation für die Kursstufe.

- Python: `elektrische_feldlinien.py` (Python 3, NumPy, Matplotlib, Tkinter).
- HTML: `index.html` (eigenständige Browser-Version, ohne externe Bibliotheken).

## Python- und HTML-Version (freigegeben)

- Punktladungen: Coulomb-Feld im ebenen Schnitt; Vorlagen, freie Anordnung von maximal zehn Ladungen, ±Q/±2Q/±3Q, Verschieben und Löschen.
- Ergänzende Linien bei ungleichnamigen Ladungen auch vom sichtbaren Bildrand; nicht abgeschlossene numerische Linien werden nicht gezeichnet. Feldlinien sind keine Teilchenbahnen.
- Plattenkondensator: wahlweise homogenes Modell oder Randfelder aus einem 2D-Panellösungsmodell langer Leiterstreifen mit konstanten Leiterpotenzialen und gleich großen, entgegengesetzten Gesamtladungen pro Länge.
- Punktladung vor einer geerdeten, ideal unendlichen Metallplatte: Spiegelladungsmethode.
- Umschaltbare positive/negative Probeladung zeigt die Richtung der Kraft. Längen/Ladungen sind relative Modellgrößen, Pfeillängen nicht maßstäblich.
- 14 Modelltests erfolgreich (`python elektrische_feldlinien.py --test`). Statische Feldlinienbilder grafisch geprüft. Python vom Nutzer für die HTML-Umsetzung freigegeben.
- HTML: 15 Modelltests erfolgreich (`modelTests()`), numerischer Vergleich für sechs Kondensator-Konfigurationen (Feld, Potenziale, Linienanzahl), Interaktionslogik mit simulierten DOM-Ereignissen geprüft. Browserprüfung und Nutzerfreigabe erfolgt; ein Cache-Problem wurde durch Neuladen behoben.

Die bisherigen Dateien im zentralen Portal bleiben erhalten.
