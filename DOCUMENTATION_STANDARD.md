# Scientific C++ Stack — Documentation standard

## Scope / Périmètre

Applies to interpolation, ode, frames, orbit, times, optimisation and astro.
S'applique aux sept bibliothèques. English and French are equally authoritative.

## Site architecture / Architecture du site

Both languages have exactly five primary navigation sections, in this order:

| English | Français |
|---|---|
| 1. User Guide | 1. Guide utilisateur |
| 2. Course | 2. Cours |
| 3. API Reference | 3. Référence API |
| 4. Tests and Coverage | 4. Tests et couverture |
| 5. Benchmarks | 5. Performances |

Each course chapter integrates mathematical fundamentals and practical exercises; no separate Fundamentals or Practicals navigation sections. Chaque chapitre associe théorie et pratique sans séparation explicite.

Publish independent Sphinx builds at /en/ and /fr/, with localized navigation and a permanent language switch preserving the equivalent page and anchor when available. Publier deux sites localisés avec un sélecteur permanent conservant la page équivalente et, si possible, son ancre.

Tests and Coverage contains scientific validation, test catalogue, CI outcomes and measured line/branch coverage. Benchmarks contains controlled performance measurements, environment and methodology. Missing measurements must be explicitly unavailable, never inferred from test durations. Les résultats et mesures manquants sont signalés comme indisponibles.

## Required deliverables / Livrables obligatoires

- Bilingual user guide and mathematical course: derivations, assumptions, algorithms, numerical conditioning, complexity and limitations.
- Guide et cours bilingues : démonstrations, hypothèses, algorithmes, conditionnement, complexité et limites.
- Doxygen coverage of public classes, constructors, overloads, functions, templates, aliases, enums, configuration fields and numerical core kernels.
- Couverture Doxygen des classes, constructeurs, surcharges, fonctions, templates, alias, énumérations, champs et noyaux numériques.
- Compilable examples and stable reciprocal links between theory, API and validation.
- Exemples compilables et liens réciproques stables entre théorie, API et validation.
- Scientific test descriptions: objective, independent reference, input domain, tolerance and rationale.
- Description des tests : objectif, référence indépendante, domaine, tolérance et justification.
- Commit-specific CI results, explicit missing reports, convergence and performance studies where relevant.
- Résultats CI associés au commit, rapports absents signalés, études de convergence et de performances pertinentes.

## Doxygen authoring / Rédaction

Use one source header, with language-specific comment blocks:

```cpp
/**
 * @~english
 * @brief Evaluates the interpolant.
 * @param X Query coordinate.
 * @return Interpolated value.
 * @~french
 * @brief Évalue l'interpolant.
 * @param X Abscisse d'évaluation.
 * @return Valeur interpolée.
 * @~
 */
```

Document actual contracts, not guessed guarantees. Include units, ownership, thread safety, exceptions and complexity where relevant. Keep both languages synchronized. Generate separate XML trees using OUTPUT_LANGUAGE English and French. Extraction alone is not coverage: audit undocumented declarations separately with EXTRACT_ALL=NO.

Documenter les contrats réels, unités, propriété des ressources, concurrence, exceptions et complexité. Synchroniser les traductions. Générer deux arbres XML. L'extraction seule ne prouve pas la couverture.

## Definition of done / Critères de clôture

- [ ] Implementation and scientific tests complete / Implémentation et tests scientifiques terminés.
- [ ] Supported CI configurations pass / CI verte dans les configurations supportées.
- [ ] Public API and relevant core documented in both languages / API et noyaux documentés dans les deux langues.
- [ ] Both courses and cross-references updated / Cours et liens actualisés.
- [ ] Examples compiled and tested / Exemples compilés et testés.
- [ ] Numerical assumptions and limitations documented / Hypothèses et limites documentées.
- [ ] Strict documentation build passes / Génération documentaire stricte réussie.

## Publication and evidence / Publication et preuves

Sphinx + MyST + Breathe + Doxygen; GitHub Pages deployment from trusted main builds only. PR builds validate references without deploying. Test results must be tied to the exact source commit; missing data must never be reported as passing. Benchmark runtimes must be distinguished from unit-test durations. Record platform, compiler, options, sample counts and reference solutions.

La publication provient uniquement de main. Les PR valident les liens sans déployer. Les résultats correspondent au commit exact. Les durées des tests ne sont pas des benchmarks. Préciser plateforme, compilateur, options, échantillons et références.

## Adoption / Adoption

Interpolation is the pilot. Existing gaps are tracked explicitly; this standard does not imply that legacy documentation already complies. Reuse the validated infrastructure in the remaining six repositories.
Interpolation est le pilote. Les lacunes existantes restent explicites ; le standard ne signifie pas que la documentation historique est déjà conforme.

## Editorial consistency / Cohérence éditoriale

English is the reference text; French must faithfully translate every section, example, equation, table and illustration. Do not manually number headings. Use Sphinx numbering only if requested. Use `$...$` for inline mathematics and standalone `$$` delimiter lines for display mathematics. Inspect the rendered equations in both languages; successful Sphinx compilation alone is insufficient.

L’anglais est le texte de référence ; le français doit traduire fidèlement chaque section, exemple, équation, tableau et illustration. Ne pas numéroter manuellement les titres. Utiliser la numérotation Sphinx uniquement sur demande. Utiliser `$...$` pour les mathématiques en ligne et des délimiteurs `$$` sur des lignes séparées pour les équations centrées. Vérifier visuellement les équations dans les deux langues ; une compilation Sphinx réussie ne suffit pas.

## Printable manuals / Manuels imprimables

Generate one complete A4 PDF per language from the same Sphinx sources as HTML, using LaTeX. Include the project logo, version, author, license information and all five sections. Publish both PDFs on Pages and retain CI artifacts. Validate both LaTeX builds before deployment; chapter numbering is generated, never written in headings. Release attachment is a separate release workflow responsibility.

Générer un PDF A4 complet par langue depuis les mêmes sources Sphinx que le HTML, avec LaTeX. Inclure le logo, la version, l’auteur, les informations de licence et les cinq rubriques. Publier les deux PDF sur Pages et conserver les artefacts CI. Valider les deux compilations LaTeX avant publication ; la numérotation des chapitres est automatique.

### Local build / Génération locale

From the repository root, install Doxygen, Python dependencies (`pip install -r docs/requirements.txt`), LuaLaTeX, latexmk, French LaTeX language support and rsvg-convert (all on PATH). On Windows, WSL with the Ubuntu packages listed in the docs workflow is a supported approach to try.

```bash
doxygen Doxyfile
(cat Doxyfile; printf '\\nOUTPUT_LANGUAGE = French\\nOUTPUT_DIRECTORY = doxygen-fr\\n') | doxygen -
python docs/generate_validation.py --reports ci-reports --sha "$(git rev-parse HEAD)" --run-url ""
python docs/build_localized.py --pdf
```

Output / Résultat: `docs/_build/html/en/interpolation-en.pdf` and `docs/_build/html/fr/interpolation-fr.pdf`.
