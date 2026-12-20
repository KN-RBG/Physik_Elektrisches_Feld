# 18 – Kapazitätsbestimmung bei linearer Spannungsänderung

[HTML starten](https://kn-rbg.github.io/Physik_Elektrisches_Feld/simulationen/18_kapazitaet_spannungsrampe/simulation.html) · [Python-Datei herunterladen](https://raw.githubusercontent.com/KN-RBG/Physik_Elektrisches_Feld/main/simulationen/18_kapazitaet_spannungsrampe/kapazitaet_spannungsrampe.py)

## Untersuchung

- Ideale ansteigende oder abfallende Spannungsrampe; Maximalspannung und Rampendauer T einstellbar. Einzelkondensator oder zwei bis vier Kondensatoren in Reihen- bzw. Parallelschaltung.
- Zwei verschiebbare Zeitmarken (auch direkte Eingabe); synchronisierte Diagramme U(t), I(t), Q(t). Steigungsdreieck für ΔU/Δt, schattierte Fläche unter I(t) für ΔQ.
- Auswertung C = IΔt/ΔU mit Vorzeichen. Bei abfallender Spannung sind I und ΔU negativ, C bleibt positiv. Bei identischen Zeitpunkten keine Auswertung.
- Schaltbild und Tabelle mit Messgrößen, gemessener und theoretischer Gesamtkapazität. Theoretischer Wert und Kapazitätswerte im Schaltbild ausblendbar; Eingabewerte bleiben sichtbar.
- Ideale Bauteile und idealer Spannungsgenerator, keine parasitären Widerstände oder Messfehler. Änderung von T hält t₁/T und t₂/T konstant.

## Start

Python 3 mit tkinter, numpy, matplotlib und Pillow. Start mit `python kapazitaet_spannungsrampe.py`, Selbsttest mit `python kapazitaet_spannungsrampe.py --test`.

7 automatisierte Testgruppen einschließlich 400 zufälliger Parametersätze für jeweils drei Schaltungstypen und zwei Rampenrichtungen (2400 Modellfälle), Grenzfälle und Grafikrendering bestanden. HTML-Version mit 2400 Python/JavaScript-Vergleichsfällen und simulierter DOM-Bedienprüfung einschließlich Zeitmarken und Grafik-Grenzfällen getestet. Klassisches Spannungsquellensymbol in beiden Versionen. Echter Browser-Praxistest offen.
