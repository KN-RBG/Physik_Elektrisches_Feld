# 03 – Leiter, Influenz und elektrische Abschirmung

Python 3, NumPy, Matplotlib, Tkinter. Start: `python leiter_influenz.py`. Tests: `python leiter_influenz.py --test`.

## Bedienung

- Drei Modi: Influenz mit leerem Hohlraum, Hohlraum mit verschiebbarer Linienladung, homogener ohmscher Leiter.
- Äußere Feldstärke, Linienladung und deren Position bzw. Spannung und Leitfähigkeit über Regler oder synchronisierte Zahlenfelder einstellen. Die violette Messsonde lässt sich im Diagramm ziehen oder über zwei Zahlenfelder positionieren.
- Geerdeter bzw. isolierter, insgesamt neutraler Leiter; zuschaltbare Feldvektoren, Oberflächenladungsverteilung und Äquipotenziallinien. Die Verteilung der Oberflächenladungsdichte über den Winkel wird separat angezeigt.
- Auswertung der Feldkomponenten, des Betrags und relativen Potenzials; Ladungen pro Leiterlänge. Im ohmschen Modell zusätzlich Stromdichte und linearer Potenzialverlauf.

## Modell und Grenzen

Elektrostatik: analytischer 2D-Querschnitt eines unendlich langen leitenden Hohlzylinders mit Außenradius 1 m und Innenradius 0,6 m im ursprünglich homogenen Außenfeld. Es handelt sich nicht um ein 3D-Kugelmodell. Die Innenladung ist eine parallele unendlich lange Linienladung (µC/m); ihre Position ist auf der x-Achse veränderbar. Das Potenzial des Leiters ist die Referenz. Bei neutralem isoliertem Leiter kompensieren sich innere und äußere Gesamtflächenladungen pro Länge; bei Erdung bleibt die äußere Nettoladung im gewählten homogenen Feld null. Ohne Innenladung unterscheiden sich die beiden Feldbilder in diesem Modell nicht. Die Feldvektoren sind lokale Richtungs- und Stärkeinformationen, keine Feldlinien; Pfeillängen sind begrenzt. An idealen Grenzflächen sind die einseitigen Feldwerte zu unterscheiden.

Ohmscher Leiter: homogener Leiter der Länge 2,8 m, ideale Kontakte, Eₓ = U/L und Jₓ = κEₓ. Das Außenfeld und die Oberflächenladung der stromdurchflossenen Anordnung werden nicht berechnet.

Elf Modell- und Eingabetests bestanden. Grafische Prüfung statischer Diagramme für drei Modi einschließlich beider Erdungszustände durchgeführt. Interaktiver GUI-Praxistest offen. HTML verfügbar; 11 Modelltests, ein Eingabetest und 10 simulierte DOM-/Canvas-Oberflächenprüfungen erfolgreich. Endgültige Browserprüfung nach GitHub-Pages-Veröffentlichung offen.

[HTML-Simulation starten](https://kn-rbg.github.io/Physik_Elektrisches_Feld/simulationen/03_leiter_influenz_abschirmung/). Eigenständig ohne externe Bibliotheken.
