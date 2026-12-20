# 12 – Energie im Kondensatorfeld

Kursstufe, Skriptkapitel 1.14.

[Python-Datei herunterladen](https://raw.githubusercontent.com/KN-RBG/Physik_Elektrisches_Feld/main/simulationen/12_kondensatorenergie/kondensatorenergie.py)

[HTML-Simulation starten](https://kn-rbg.github.io/Physik_Elektrisches_Feld/simulationen/12_kondensatorenergie/simulation.html)

[QR-Code (SVG)](https://kn-rbg.github.io/Physik_Simulationen/assets/qr/kondensatorenergie.svg)

## Untersuchungen

- Herleitung der Energiegleichung beim quasistatischen Aufladen: Ausgangsweise ungeladen; Kapazitätsparameter bei positiver Spannung gesperrt, über „Kondensator entladen“ wieder freigeben. U(Q)-Diagramm mit farbiger Dreiecksfläche, Energie-Spannungs-Diagramm und Formeln für gespeicherte Energie und Energiedichte.
- Änderung des Plattenabstands oder des seitlichen Dielektrikum-Einfüllfaktors bei angeschlossener Spannungsquelle bzw. isoliertem Kondensator. Ausgangszustand mit positiver Spannung über die Schaltfläche speichern; danach sind Fläche, Material und Ausgangsspannung gesperrt. Plattenabstand und Einfüllfaktor bleiben änderbar.
- Tabelle für Ausgangs- und aktuellen Zustand, Energiebilanz mit Vorzeichen (Feldenergieänderung, Quellenarbeit, äußere mechanische Arbeit). Positive Arbeit bedeutet Zufuhr.
- Einzugskraft bei teilweise seitlich eingeführtem Dielektrikum (quadratische Platten; keine Randfelder).
- Alle numerischen Regler mit direkten Eingabefeldern. Energiedichten zuschaltbar.

## Modell

Ideale quasistatische Zustände. Luft näherungsweise Vakuum, lineares Dielektrikum, seitlicher Einschub über gesamte Spaltdicke. Keine Randfelder, Verluste oder Durchschlagsgrenzen. Fläche und Material gelten für beide Vergleichszustände; d und Einfüllfaktor des Ausgangszustands werden separat gespeichert. Die Spannungseingabe beschreibt im Änderungsmodus die Ausgangsspannung, auch bei festgehaltener Ladung. Die Fläche unter U(Q) ist gespeicherte Energie, nicht die gesamte Quellenarbeit eines RC-Ladevorgangs an konstanter Spannung.

## Start und Prüfung

Python 3 mit tkinter, numpy, matplotlib, Pillow. Start: `python kondensatorenergie.py`. Selbsttest: `python kondensatorenergie.py --test`.

Acht Testgruppen bestanden, darunter 400 zufällige Vergleichsfälle beider Randbedingungen (Energiedichte, Ladung, Energiebilanz), Grenzfälle, Einzugskraft, Eingaben, Parametersperre und Grafikrendering. Python-Version nach Nutzerfeedback überarbeitet und für HTML freigegeben. 400 numerische Python/HTML-Vergleichsfälle, 20 Parametersperr- und 8 Eingabetests sowie simulierte DOM-Bedienprüfung bestanden. Browser-Praxistest steht aus.
