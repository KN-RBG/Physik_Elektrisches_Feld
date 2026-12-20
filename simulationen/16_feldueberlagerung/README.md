# 16 – Überlagerung elektrischer Felder

[HTML starten](https://kn-rbg.github.io/Physik_Elektrisches_Feld/simulationen/16_feldueberlagerung/simulation.html) · [Python-Datei herunterladen](https://raw.githubusercontent.com/KN-RBG/Physik_Elektrisches_Feld/main/simulationen/16_feldueberlagerung/feldueberlagerung.py)

## Untersuchung

- Zwei bis vier Punktladungen mit veränderbarer Ladung und frei einstellbarer Position. Fünf vordefinierte Anordnungen.
- Ladungen und Sonde mit der Maus verschieben; Schieberegler und direkte Zahleneingabe für Positionen und Ladungen.
- Farbcodierte Einzelvektoren und grüner resultierender Vektor; gemeinsame automatische Skalierung im Feldbild. Separates Vektordiagramm mit Achsen in kV/m: Pfeilkette oder bei zwei Ladungen Parallelogramm.
- Neutralpunkte können eingeblendet und mit der Sonde angefahren werden. Für zwei wirksame Ladungen analytische Lösung, für drei und vier numerische Suche im Einstellbereich ±20 cm (keine Vollständigkeitsgarantie).
- Ideale Punktladungen im Vakuum, kein Messwert näher als 0,25 cm an einer aktiven Ladung. Mindestabstand der Ladungen 0,5 cm. Neutralpunktkoordinaten intern ungerundet; Eingabefelder zeigen diese gerundet an.
- Keine Feldlinien und kein zusätzlicher Übungsmodus, damit die Vektoraddition im Vordergrund steht.

## Start

Python 3 mit tkinter, numpy, matplotlib und Pillow. Start mit `python feldueberlagerung.py`, Selbsttest mit `python feldueberlagerung.py --test`.

9 automatisierte Testgruppen einschließlich 400 zufälliger Modellfälle, analytischer und numerischer Neutralpunkte, Eingaben und Grafikrendering bestanden. HTML-Version mit 400 Python/JavaScript-Vektorvergleichsfällen, 105 Neutralpunkt-Konfigurationen und simulierter DOM-Bedienprüfung getestet. Echter Browser-Praxistest offen. Transparente Formelbeschriftungen und dynamische Indizes der ausgewählten Ladung.
