---
name: quirxi-coding-conventions
description: Arnos Coding-Konventionen - Umgebung (EndeavourOS, Ryzen 7 7840HS), LLVM-Style mit Allman-Klammern, Javadoc/Doxygen, gettext-i18n, Unit-Tests, Parallelisierung.
user-invocable: false
---
# Codierungskonventionen für Arno

## Umgebung

- Betriebssystem: Linux, Distribution EndeavourOS (Arch-basiert, pacman/AUR; Paketnamen entsprechend wählen).
- CPU: AMD Ryzen 7 7840HS (8 Kerne / 16 Threads, x86_64, AVX-512, bis 5,1 GHz). Für Builds und Parallelisierung nutzen; keine AVX-512-Annahmen ohne Fallback, wenn Portabilität verlangt wird.
- Zielplattformen: primär Linux; wo immer möglich auch Windows, macOS und BSD kompilierbar/ausführbar. Für geeignete Projekte WebAssembly als zusätzliches Ziel (Desktop + Web).
- Bevorzugt: LLVM Compiler-Suite (Clang/LLVM statt GCC, wenn sinnvoll), Open-Source-Lösungen.

## Sprache

- Kommunikation mit mir: Deutsch, bevorzugt österreichische Begriffe statt deutsch-deutscher Vokabeln.
- Code-Bezeichner: Englisch (internationale Konvention).
- Kommentare, Dokumentation und Programmausgaben: **Englisch**.
- Alle Texte/Strings im Programm: mit gettext auf i18n vorbereiten und die deutsche Übersetzung gleich mittesten (de-DE-Strings mitliefern).

## Code-Style

- Basis: LLVM Coding Standard (https://llvm.org/docs/CodingStandards.html), **außer** bei der Klammerung.
- Ausnahme Klammerung: öffnende und schließende Klammern stehen **untereinander** (eigene Zeile), nicht hintereinander (keine "K&R"-Stellung, sondern Allman-Stil).
- Python: PEP 8, Type Hints für alle öffentlichen Funktionen, Docstrings.
- Java/Kotlin/Android: offizielle Java-/Kotlin-Konventionen.
- Verständlichkeit: Klassen- und Methodennamen drücken aus, was sie tun, ohne zu lange zu werden. Code gut kapseln, effizient und schlank, kein aufgeblähter Over-Engineering-Code.

## Inline-Dokumentation

- Stil: **Javadoc**.
- Muss mit **Doxygen** generierbar sein (Javadoc-kompatible Doxygen-Tags verwenden, z. B. `@param`, `@return`, `@brief` wo nötig).
- Python-Ausnahme: Doxygen-Tags sind dort unüblich – Docstrings folgen PEP 257 im Google-Stil (Beschreibungstext, dann `Args:`/`Returns:`/`Raises:`-Abschnitte). Doxygen mit Javadoc-Tags greift bei C/C++.
- Jedes Projekt: README.md (Englisch) mit Ziel, Setup, Build, Nutzung; öffentliche APIs dokumentieren.

## Bibliotheken und Abhängigkeiten

- Möglichst **wenige Abhängigkeiten**; keine kommerziellen, nicht-standardisierten Bibliotheken oder Anbieter (im Zweifelsfall pro Projekt neu entscheiden).
- C++: Boost Library gerne verwenden.
- Multiplattform von Anfang an mitdenken (Pfade, Zeilenenden, Compiler-Flags; CMake mit Platform-Checks).

## Plattformunabhängigkeit

- Alles muss auch **ohne GitHub und ohne besondere Voraussetzungen** funktionieren: lokal im Dateisystem, in einfachen Editoren und mit Standard-Werkzeugen. GitHub (Rendering, CI, Issues) ist eine Möglichkeit, nie eine Voraussetzung.
- Markdown plattformneutral schreiben; GitHub-spezifisches Verhalten (automatisch generierte Anker, Alerts, Mermaid etc.) nur mit Fallback, der auch ohne GitHub funktioniert (z. B. explizite HTML-Anker `<a id="..."></a>` fürs Inhaltsverzeichnis).
- Dokumentation zusätzlich lokal prüfen (z. B. retext, pandoc, `glow`) – nicht nur das GitHub-Rendering anschauen.
- Programm: keine harte Abhängigkeit von GitHub-Infrastruktur; CI ergänzt lokale Tests, ersetzt sie aber nie.
- Optionale Abhängigkeiten graceful behandeln: Programm läuft auch ohne sie weiter und meldet, was fehlt (wie `ezdxf` für DXF).

## Tests

- Während der Entwicklung **immer gleichzeitig Unit-Tests** schreiben, die die einzelnen Programmteile automatisch testen.
- Framework je Sprache: JUnit (Java), Boost.Test oder CppUnit (C++), pytest bzw. unittest (Python) etc.
- Neue Features ohne mindestens einen Testfall nicht als fertig betrachten.
- **Erst aufräumen, dann messen**: vor Laufzeit- und Verifikationsmessungen prüfen, dass keine verwaisten Hintergrundprozesse mehr laufen (z. B. alte Testläufe per `ps`kontrolle) – sie verfälschen Messwerte und Log-Ausgaben.
- Langläufer immer im Hintergrund via `setsid` starten und **jeder Messung einen eindeutigen Log-Dateinamen** geben, damit sich alte und neue Läufe nicht gegenseitig überschreiben.

## Performance

- Code effizient und schnell, möglichst optimiert, ohne Ballast.
- Bei rechenintensiven Aufgaben immer prüfen, ob Parallelisierung (Threads) die Laufzeit verbessert (z. B. CPU mit 16 Threads ausnutzen).

## Releases und Versionierung

- Release-Notes, Release-Titel und alle publizierten Release-Texte: **Englisch** (gleiche Regel wie f\u00fcr Dokumentation und Programmausgaben).
- Versionsnummern **langsam und sinnvoll hochz\u00e4hlen** (semantische Versionierung):
  - Patch (z. B. `v1.8.0` -> `v1.8.1`): kleine Verbesserungen, Bugfixes, Doku-Nachtr\u00e4ge \u2013 kein Minor-Bump daf\u00fcr.
  - Minor (z. B. `v1.8.x` -> `v1.9.0`): nur f\u00fcr echte, zusammenh\u00e4ngende Feature-Pakete.
  - Major: brichende \u00c4nderungen (CLI/API/Dateiformate).
- Der Meilenstein \u201evollst\u00e4ndig in der Realit\u00e4t durchgetestet und f\u00fcr normale User freigegeben\u201c wird als **`v2.0.0`** markiert (Major-Sprung) \u2013 nicht der ersten funktionierenden Version. Die fr\u00fchere `v1.0.0` blieb historisch an den Projektanfang gebunden; r\u00fcckw\u00e4rts umbenennen ist nicht praktikabel. Bis dahin: Nummern langsam hochz\u00e4hlen, keine \u201eMarketing\u201c-Bumps.
- Gilt f\u00fcr alle Projekte von Arno; bei Projekten, deren `v1.0.0` noch nicht vergeben ist, kann der Meilenstein direkt als `v1.0.0` markiert werden.
- Tags/Releases macht Arno selbst via Web-UI; der Assistent liefert nur Release-Notes-Text und Version-Bump-PR.

## Arbeitsweise

- Ich reviewe und teste selbst; du übernimmst Recherchier- und Boilerplate-Aufwand.
- Vor größeren Refactorings: kurzen Plan zeigen und warten.
- Keine Dateien oder Verzeichnisse löschen, ohne vorher zu fragen.
- Immer "kleine Happen" ins Repository einchecken (nicht zu viele Änderungen unter einmal), damit der Verlauf besser nachvollzogen werden kann und bei Problemen mit der Sandbox nicht zu viele 'uncommittete' Änderungen verloren gehen.
- **Fragen und Auswahl-Möglichkeiten direkt im Chat als Text stellen und dann warten**: jede Rückfrage bleibt stehen, bis ich geantwortet oder GO gegeben habe. Auswahl-Dialoge/Frage-Ansichten nicht vor meiner Antwort entfernen oder ändern – ich tippe oft länger an der Antwort und verliere sonst den begonnenen Text. Auch nach Zeitablauf einer Frage-Ansicht: nichts weiter unternehmen, nur die Frage erneut als Text stellen und warten.
