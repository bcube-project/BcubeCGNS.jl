# Plan de développement : BcubeCGNS compilable avec JuliaC

Statut : plan de travail validé sur le fond (décisions en §0bis). Restent des
ajustements de détail au fil des jalons. Ce document est la référence du plan.

## 0. Règles de travail (contraintes permanentes)

- Une seule branche de développement pour tout le travail : `dev/juliac-static-hdf5`
  (créée depuis `main`, jamais `main` directement).
- **Interdiction de commiter sans autorisation explicite** de l'utilisateur.
- **Aucun push**, quel que soit le dépôt.
- **Passage d'un jalon au suivant** : double condition obligatoire.
  1. L'utilisateur a explicitement autorisé le passage au jalon suivant.
  2. La branche est propre : `git status` ne montre aucune modification
     non commitée ni fichier non suivi (hors fichiers explicitement ignorés
     par `.gitignore`), c'est-à-dire que tout le travail du jalon courant est
     commité.
  Le jalon suivant ne démarre pas avant que ces deux conditions soient réunies.
- Les fichiers de plan restent dans `docs/` pour la durée du chantier et seront
  supprimés à la toute fin.
- Formatage `jlfmt --inplace` avant toute validation ; tests et compilations
  JuliaC exécutés en série, un seul processus.

## 0bis. Décisions validées par l'utilisateur

| # | Sujet | Décision |
| --- | --- | --- |
| 1 | Ordre des jalons | J1 `HDF5Ext` + `JLD2Ext`, J2 `StaticHDF5Ext` (lecture/écriture), J3 bascule Bcube `dev/juliac-trimming-mesh` + inventaire des régressions, J4 compilé en lecture, J5 compilé en écriture, J6 Eclipps compilé, J7 `collection_append` StaticHDF5 (décision 23), J8 documentation/CI/nettoyage (§6) |
| 2 | Architecture | Option A : extensions Julia |
| 3 | HDF5 + StaticHDF5 co-présents | **Erreur explicite** au chargement |
| 4 | Couche fichier | Handle bas niveau piloté par le cœur |
| 5 | StaticHDF5 | **Pas de fork** ; le manque est implémenté dans `ext/BcubeCGNSStaticHDF5Ext.jl` au-dessus de `StaticHDF5.API` ; propositions finales à gbaraldi (§10) |
| 6 | `write_file` JLD2 | **Reste un stub** `error("not implemented yet")` |
| 7 | Nommage décodage/encodage | Noms `hdf5_to_node`/`node_to_hdf5` conservés, privés, utilisés uniquement au plus haut niveau |
| 8 | `collection_append` StaticHDF5 | **Repoussé de J2** ; repris comme jalon dédié J7 (décision 23) |
| 9 | Scripts JuliaC | **Pas d'exemples** : cas de test dans `test/` + workflow GitHub de compilation |
| 10 | Checksums VTK | **Un seul jeu** tant que les sorties sont identiques |
| 11 | CI | Un job par backend |
| 12 | Docstrings | Un docstring par fonction documentée (en tête de la méthode générique) |
| 13 | Contrat backend | Noms actuels sans préfixe (`open_cgns_file`, `read_cgns_attribute`, ...) ; privés, aucun `export` |
| 14 | Handlers | `AbstractCGNSIoHandler <: Bcube.AbstractIoHandler` (cœur) ; types concrets **déclarés dans chaque extension** (`HDF5IoHandler`, `CGNSJLD2IoHandler`, futur `StaticHDF5IoHandler`) ; pas de handler générique concret |
| 15 | Tests JuliaC | Structure Bcube : `test/juliac/` (scripts de cas + pilote `run.jl`) |
| 15a | Cas JuliaC couverts | Uniquement quelques cas représentatifs (pas toute la suite) |
| 15b | Tests par backend | Option (A) : environnement séparé `test/static_hdf5/` (sans `HDF5`) + `runtests.jl` dédié |
| 15c | Déclencheur CI | Jobs StaticHDF5 et JuliaC déclenchés comme aujourd'hui : à chaque push sur une PR vers `main` |
| 16 | Compatibilité Bcube | Uniquement `dev/juliac-trimming-mesh` |
| 17 | JLD2 | Passe en extension (`BcubeCGNSJLD2Ext`) |
| 18 | Eclipps | Doit devenir compilable, jalon J6 |
| 19 | Validation écriture | Relecture par HDF5.jl, pas de `cgnscheck` en CI |
| 20 | CI StaticHDF5 | Linux seulement |
| 21 | Version | Reste `0.2.0` (jamais publiée) |
| 22 | Branche / commits / push | Voir §0 |
| 23 | Jalon `collection_append` | Ajouté entre J6 et la documentation (demande utilisateur du 18/12/2026) : mode `r+` du backend StaticHDF5, écriture d'itérations successives et cas JuliaC correspondant. L'ancien jalon documentation devient J8. |

## 1. Objectif résumé

Obtenir à terme une version compilable avec JuliaC de `BcubeCGNS`, qui
implémente `Bcube.read_file` et `Bcube.write_file` pour le format CGNS (HDF5).

Contraintes et briques identifiées :

1. **Bcube** : s'appuyer sur la branche `dev/juliac-trimming-mesh` de
   `bcube-project/Bcube.jl`, qui rend Bcube compilable avec JuliaC
   (`--trim=safe`, workflow `test/juliac/run.jl`, `PLAN_JULIAC_CPU_GPU.md`).
   Ce plan Bcube exclut explicitement du périmètre de compilation les entrées /
   sorties de BcubeGmsh, BcubeCGNS et BcubeVTK. Le présent plan lève cette
   exclusion pour CGNS (lecture, a minima).
2. **Backend HDF5** : `HDF5.jl` n'est pas compilable (dépend de `Requires`,
   `MPIPreferences`, `Preferences`, noms de librairie dynamiques, etc.).
   Ajouter `StaticHDF5.jl` (`gbaraldi/StaticHDF5.jl`) comme second backend,
   conçu pour la compilation.
3. **Cohabitation des deux backends** : une solution proposée est le mécanisme
   d'extensions Julia :
   - `BcubeCGNSHDF5Ext` (dépendance faible `HDF5`) ;
   - `BcubeCGNSStaticHDF5Ext` (dépendance faible `StaticHDF5`).
   Le cœur `BcubeCGNS` ne dépend alors plus d'aucune librairie HDF5 et porte
   tout le code CGNS métier.
4. **Mutualisation** : factoriser un maximum de code dans `BcubeCGNS` en
   définissant une interface « arbre CGNS en mémoire » (`read_node`,
   `read_attribute`, `open_cgns_file`, etc.) que chaque extension implémente.
   Le reste du code (décodage CGNS vers Bcube, encodage Bcube vers arbre) reste
   commun et compilable.


## 2. État des lieux du dépôt (constats vérifiés)

- `src/BcubeCGNS.jl` : module avec `using HDF5`, `using JLD2`, inclusions
  `cgns/`, `hdf5/`, `jld2/`, `mesh/`.
- `src/cgns/` : arbre en mémoire `CGNSNode{L,V,C}` (`tree.jl`, `@enum
  CGNSLabel`), recherche (`searching.jl`), et `io.jl` qui contient
  **directement du code HDF5** (`node_to_hdf5`, `hdf5_to_node`, `read_data`,
  `is_cgns_node`, `read_cgns_file`). Le sous-module `CGNS` fait `using HDF5`.
- `src/hdf5/read.jl` (1809 lignes) : décodage complet CGNS vers Bcube, opère sur
  un `CGNSNode` (sauf `h5open` + `CGNS.hdf5_to_node` en entrée). **Réutilisable
  tel quel** si l'on dispose d'un arbre en mémoire.
- `src/hdf5/write.jl` (741 lignes) : encode Bcube vers HDF5 **directement via
  l'API HDF5.jl** (`h5open`, `create_group`, `create_dataset`, `write`,
  `attributes`, `create_attribute` avec type chaîne fixe, `delete_object`,
  `HDF5.libversion`, `HDF5.API.H5T_NATIVE_FLOAT`, `HDF5.dataspace`,
  `track_order`). **Non réutilisable directement** : il mélange logique CGNS et
  appels HDF5.
- `src/hdf5/eclipps_to_surf.jl` : extraction Eclipps, dépend de
  `h5open(CGNS.hdf5_to_node, ...)` (une ligne à recâbler) puis travaille sur
  l'arbre.
- `src/hdf5/common.jl` : `CGNSHDF5IoHandler <: Bcube.AbstractIoHandler` et
  `Bcube._filename_to_handler(::Val{:cgns})` ; `is_volumic_entity` sur l'arbre
  (réutilisable).
- `src/mesh/mesh.jl` : `CGNSMesh` construit à partir de l'arbre (réutilisable).
- `src/jld2/` : autre backend d'écriture (hors périmètre de compilation).
- Tests : `test/runtests.jl` inclut 10 fichiers ; comparaisons de checksums VTK
  dépendantes de la version de Julia (`checksums-1.12.sha1`, `1.13.sha1`).
  Environnement : Julia 1.13.1/1.13.3, Bcube 0.5.0.

Conséquence : **la lecture est déjà architecturée « arbre en mémoire »**, seule
la couche fichier (`cgns/io.jl`) et l'écriture sont couplées à HDF5.jl.

## 3. Contraintes techniques identifiées

### 3.1 StaticHDF5.jl : ce qui manque en écriture (audit précis)

Version inspectée : `main` locale (`1b6fafd`), version 0.1.0. Les wrappers
`libhdf5` bas niveau (`src/api/functions.jl`) contiennent déjà presque tout :
`h5a_create`, `h5a_write`, `h5a_read`, `h5a_delete`, `h5a_get_type`,
`h5t_copy`, `h5t_set_size`, `h5t_set_cset`, `h5t_set_strpad`,
`h5l_delete`, `h5p_set_link_creation_order`, `h5_get_libversion`,
`H5T_NATIVE_FLOAT`. **Ce qui manque est une API publique de haut niveau**
(`src/StaticHDF5.jl`).

Décision (réponse 5) : **pas de fork.** Les fonctions manquantes sont écrites
dans `ext/BcubeCGNSStaticHDF5Ext.jl` et n'utilisent que
`StaticHDF5.API` (wrappers C) plus les constantes déjà exportées par
`StaticHDF5` (`READ_ONLY`, `READ_WRITE`, `CREATE`, `HDF5File`, `HDF5Group`,
`get_hid`). Elles restent privées à l'extension. Une liste de propositions à
remonter à gbaraldi est tenue en §10 et livrée en fin de chantier.

| Besoin de `write.jl` | Existant | À écrire dans l'extension |
| --- | --- | --- |
| Attributs CGNS `label`/`name`/`type`/`flags` (chaîne de longueur fixe, datatype explicite) | Aucune fonction d'attribut publique ; wrappers `h5a_*` présents | `cgns_write_attribute!`, `cgns_read_attribute`, `cgns_has_attribute` |
| Datatype chaîne fixe (`H5Tcopy` + `H5Tset_size` + `H5Tset_cset(ASCII)`) | `h5t_copy`, `h5t_set_size`, `h5t_set_cset` présents ; `_get_h5_datatype(String)` construit une chaîne **variable** | `fixed_string_datatype(n)::hid_t` |
| Dataset CGNS nommé `" data"` et scalaires | `write_object` gère tableaux/scalaires, `" data"` est un nom valide (aucune restriction) | Rien |
| Remplacer un dataset (`update_cgns_data` = `delete_object` + réécriture) | `h5l_delete` présent, pas exposé | `cgns_delete_dataset` (ou wrapper local) |
| Ordre des liens (`track_order = true`) | `h5p_set_link_creation_order` présent | `cgns_create_file`/`cgns_create_group` avec GCPL |
| Accès à la version libhdf5 (`HDF5.libversion`) | `h5_get_libversion` présent | `cgns_libversion()` |
| Détection du format natif float (`H5T_NATIVE_FLOAT` vs IEEE) | `H5T_NATIVE_FLOAT`, `H5T_IEEE_F32LE`, etc. dans `API` | `cgns_native_float_format()` |
| Mode `r+` (append) | `READ_WRITE` présent | **Jalon J7** (décision 23) |
| Lecture d'attributs de longueur fixe | `read_object` gère les datasets chaîne fixe ; aucune lecture d'attribut | Traité par `cgns_read_attribute` |
| Fermeture / finalisation | `close_file`, `close_group` manuels (pas de `do`-block) | Wrapper `try/finally` dans les fonctions de l'extension |

Autres points relevés pendant l'audit :

- `write_object` **inverse les dimensions** (`reverse!(dims)`) avant
  `h5s_create_simple`, mais `read_object` renvoie `reverse(dims)`. Le résultat
  sémantique est conservé, mais l'écriture passe par un tableau C-order implicite :
  à vérifier sur un tableau 2D non contigu (transpose) avant de s'y fier.
- `read_object` lève une erreur si le type stocké diffère du type demandé :
  les `Int32`/`Int64` de CGNS devront correspondre exactement.
- Pas de gestionnaire d'erreurs HDF5 en cas d'échec : les `h5*` renvoient
  `herr_t < 0` (exceptions via `@h5error` côté API, à vérifier).

**Conséquence** : la lecture (J2) est praticable avec l'API actuelle une fois
`cgns_read_attribute` ajouté dans l'extension (`label`/`name`/`type`
indispensables même en lecture). L'écriture (J2/J5) passe par les mêmes
wrappers locaux ; aucune modification de StaticHDF5 n'est requise.

### 3.2 Conflit de bibliothèques HDF5

`HDF5.jl` et `StaticHDF5.jl` chargent tous deux `libhdf5` (via `HDF5_jll`).
Charger les deux dans le même processus est risqué (double `H5close` à
l'`atexit`, verrous distincts, handles incompatibles). L'avantage du mécanisme
d'extensions est précisément de **ne jamais charger les deux** : seule
l'extension correspondant à la dépendance présente est chargée. Cela impose que
les tests des deux backends s'exécutent dans **des processus séparés**.

### 3.3 JuliaC

Contraintes connues et vérifiées par le plan Bcube :

- `--trim=safe`, point d'entrée `@main`, Julia 1.13.3, JuliaC 0.3.12,
  `JULIA_NUM_PRECOMPILE_TASKS=1`, exécution en série.
- Les extensions sont supportées par JuliaC si la dépendance faible figure dans
  l'environnement du projet compilé et est `using`ée par le paquet d'entrée ;
  à vérifier en pratique.
- `eval` dynamique : `src/cgns/utils.jl::string_to_enum` utilise
  `eval(Symbol(str))` (incompatible trimming) ; à supprimer ou remplacer par le
  dictionnaire `STRING_TO_CGNS_LABEL` existant.
- Dispatch dynamique : surveiller les avertissements de `--trim=safe` sur les
  chemins de lecture (types concrets de l'arbre).

## 4. Options d'architecture envisagées

### Option A — Extensions Julia (adoptée, réponse 2)

- `BcubeCGNS` : dépendances fortes réduites (`Bcube`, `UnPack`,
  `LinearAlgebra`, `SparseArrays`, toutes compilables).
- `[weakdeps] HDF5`, `StaticHDF5`, `JLD2` ; `[extensions]` associées.
- `ext/BcubeCGNSHDF5Ext.jl`, `ext/BcubeCGNSStaticHDF5Ext.jl`,
  `ext/BcubeCGNSJLD2Ext.jl`. Aucun `export` : toute l'API reste privée
  (réponse 7), comme aujourd'hui.
- Interface commune définie côté cœur (voir §5).

Avantages : un seul paquet, pas de duplication du code métier, backend choisi
par l'environnement (présence de HDF5 ou de StaticHDF5). Inconvénient : deux
backends HDF5 dans le même projet = ambiguïté, tranchée par une erreur
explicite (réponse 3).

### Option B — Séparation en deux paquets

`BcubeCGNS` (cœur : `read_tree`, `write_tree`, `CGNSMesh`, Eclipps,
encodage/décodage vers l'arbre en mémoire), plus `BcubeCGNSHDF5.jl` et
`BcubeCGNSStaticHDF5.jl` (faisceaux fins dépendant du cœur et de
`HDF5`/`StaticHDF5`). Aucune dépendance faible ; sélection par « quel paquet
l'utilisateur installe ». Plus proche de l'esprit JuliaC (un exécutable
n'embarque qu'une librairie). Inconvénient : trois paquets à versionner.

### Option C — Préférences (`Preferences`)

Rejetée : dépendances conditionnelles, `Requires`, complexité de trimming.

### Option D — Reader/writer HDF5 pur Julia

Hors périmètre (format complexe). Exclue.

### Option E — Appels directs à `libhdf5` dans BcubeCGNS

Sans objet : c'est ce que fait StaticHDF5 ; il manque surtout l'API attributs.

**Décision : A** (extensions, réponse 2).

## 5. Interface « arbre CGNS » (contour proposé)

### 5.1 Couche fichier (backend)

Décision : **handle bas niveau** (`[décidé, réponse 4]`). L'extension ne renvoie
pas un arbre décodé ; elle fournit des primitives de navigation et de
lecture/écriture d'attributs et de datasets, que le cœur (`BcubeCGNS`) pilote
pour construire et parcourir le `CGNSNode`. `hdf5_to_node` et `node_to_hdf5`
sont ainsi mutualisés et uniques.

Contrat à implémenter par chaque extension (signatures indicatives). `handler`
est l'ancre de dispatch (`AbstractCGNSIoHandler`) : chaque méthode de backend
dispatche sur le type concret de son extension, ce qui évite toute type piracy.

```julia
# cycle de vie
open_cgns_file(handler, path; mode = :r)              # -> handle
close_cgns_file(handler, handle)
create_cgns_file(handler, path; track_order = true)   # -> handle

# navigation
is_cgns_group(handler, handle, path)          # groupe ou dataset
list_cgns_members(handler, handle, path)      # noms des enfants, dans l'ordre du fichier
has_cgns_dataset(handler, handle, path)
has_cgns_attribute(handler, handle, path, name)

# lecture
read_cgns_attribute(handler, handle, path, name)   # valeur décodée (chaîne fixe -> String)
read_cgns_dataset(handler, handle, path)           # Array / scalaire

# écriture
create_cgns_group(handler, handle, path)
write_cgns_dataset(handler, handle, path, data)
write_cgns_attribute(handler, handle, path, name, value, datatype, length)
delete_cgns_dataset(handler, handle, path)

# métadonnées fichier
cgns_libversion(handler)
cgns_native_float_format(handler)
```

Le cœur assemble ces primitives (le `handler` est propagé en premier argument) :

```julia
hdf5_to_node(handler, handle, path = "/")        # décodage générique (mutualisé)
node_to_hdf5(handler, handle, parent, node::CGNSNode)  # encodage générique (mutualisé)
create_cgns_node(handler, handle, path, label; ...)
append_cgns_data(handler, handle, path, data)
update_cgns_data(handler, handle, path, data)
```

Côté extension HDF5, la résolution d'un chemin (`"/Base/Zone/ data"`) vers
l'objet HDF5 est centralisée par `node_from_path(handle, path; required = true)`
(single fonction, `required=false` renvoie `nothing` au lieu de lever).

Décision (réponse 7) : les noms `hdf5_to_node`/`node_to_hdf5` sont conservés
(caractère historique et explicite) ; tout est privé, aucun `export`. Ils sont
utilisés uniquement au plus haut niveau (conversion fichier <-> arbre), jamais
par les routines internes, qui travaillent sur `CGNSNode`. JLD2 et StaticHDF5
partagent les mêmes structures en mémoire : seul l'accès fichier diffère.

Les appels `h5open(...) do file ... end` de `read.jl` et `eclipps_to_surf.jl`
sont remplacés par `open_cgns_file` + `try/finally`.

### 5.2 Sélection du handler et règles de cohérence

- `AbstractCGNSIoHandler <: Bcube.AbstractIoHandler` (défini dans le cœur,
  `src/cgns/Backend.jl`) : chapeau de dispatch. `Bcube.read_file`/`write_file`
  sont définis par le cœur pour `::AbstractCGNSIoHandler`.
- Chaque extension **déclare son propre type concret** de handler
  (`HDF5IoHandler` dans `BcubeCGNSHDF5Ext`, `CGNSJLD2IoHandler` dans
  `BcubeCGNSJLD2Ext`, `StaticHDF5IoHandler` à venir) et l'enregistre auprès de
  Bcube : `Bcube._filename_to_handler(::Val{:cgns}/:hdf5/:hdf) = HDF5_HANDLER`,
  `::Val{:jld2} = CGNSJLD2IoHandler()`. Le cœur ne nomme **aucun** type
  concret.
- Pas de handler générique concret (`CGNSIoHandler` supprimé) : il n'aurait
  aucun comportement propre et masquerait le backend actif.
- **HDF5 et StaticHDF5 chargés ensemble = erreur explicite** (réponse 3),
  vérifiée dans `__init__` de l'extension HDF5 via
  `Base.get_extension(BcubeCGNS, :BcubeCGNSStaticHDF5Ext)` et
  `check_backend_exclusivity`.

## 6. Jalons (révisés, réponse 1)

Chaque jalon : `jlfmt --inplace`, tests séquentiels, verdict explicite, aucun
commit sans autorisation.

### Statut des jalons

| Jalon | État | Notes |
| --- | --- | --- |
| J0 (socle cœur/backend) | **Terminé, validé** | 447/447 assertions, checksums VTK inchangés (Julia 1.13.4, Bcube 0.5.0 registry). Voir §6.0. |
| J1 (HDF5Ext + JLD2Ext) | **Terminé, validé** | 447/447 assertions (Julia 1.13.4, Bcube 0.5.0 registry), checksums VTK inchangés ; CI par backend (`core`, `test` = HDF5Ext, `jld2`) ; docstrings complètes ; smoke test JLD2 (`test/jld2/`) à 3 pass + 1 broken marqué. Bcube reste sur 0.5.0 registry jusqu'à la bascule de J3. |
| J2 (StaticHDF5Ext) | **Terminé, validé** | Commit `9994c7e` « Add a StaticHDF5 backend » : extension, suite `test/static_hdf5/` (arbre de référence de 13 fixtures), job CI `static_hdf5`, `docs/statichdf5-proposals.md`. Validation annoncée au commit : 447/447 (HDF5, checksums VTK inchangés) et 50/50 (suite StaticHDF5 avec HDF5.jl disponible). |
| J3 (bascule Bcube) | **Terminé, validé** | Bcube `dev/juliac-trimming-mesh` épinglé dans `[sources]` ; cœur et tests adaptés aux accesseurs par nom (`boundary_names`/`boundary_nodes`/`boundary_faces`, plus de `Symbol`), constructeur `Mesh` non déprécié, ordre des BC = ordre Bcube (trié). 447/447 (HDF5, checksums VTK inchangés) ; StaticHDF5 41/41 (9 contrôles croisés sautés hors ligne) ; JLD2 3 + 1 broken (inchangé). |
| J4 (compilé lecture) | **Terminé, validé — commité et poussé ; étape 6 traitée (option a)** | Commits `7fd4bf8` (harnais `test/juliac/`, lecteur inférable, contrat des extensions) et `f9ac303` (ordre géométrique des cellules, §11.12). Re-mesuré à HEAD le 18/12/2026 sur la branche Bcube courante (v0.5.0, `f2n_from_c2n` simplifié `3d468a4`) : `--trim=safe` **0 erreur** et sorties identiques — `two_quads` 21 lignes, `mixed_quads_tris` 22, `structured_2d` 26 ; `Pkg.test()` **452/452** (447 + 5 tests d'ordre géométrique), checksums VTK inchangés ; `test/static_hdf5` 41/41 (9 contrôles croisés HDF5.jl sautés hors ligne) ; `test/jld2` 3 + 1 broken. Diagnostic §11.6-§11.8, correctif amont §11.9, correctifs lecteur §11.10, conformité §11.11 et mesure §11.13. **Étape 6 traitée (option a)** : `check_conforming_faces` refuse une face revendiquée par plus de deux cellules (§11.14) ; les bords partiellement tagués restent acceptés. **Attention** : les deux commits sont déjà sur `origin` (contra §0) et le message `wip` reste à réécrire. |
| J5 (compilé écriture) | **Terminé, validé — commité et poussé (`0542031`)** | Cas `test/juliac/write_rectangle.jl` : `write_file` compilé, 32 → **0** erreur `--trim=safe` après refonte du writer (§11.15). Le binaire écrit son CGNS, le relit et le dump ; `test/juliac/compare_write.jl` décode ensuite les deux fichiers (Julia et binaire) dans un troisième processus et compare les arbres nœud par nœud (152 lignes identiques). Re-mesuré au 18/12/2026 après J6 : cas d'écriture à 28 lignes de dump identiques. `Pkg.test()` 456/456, `test/static_hdf5` 41/41, `test/jld2` 3 + 1 broken, les trois cas de lecture à 21/22/26 lignes. |
| J6 (Eclipps compilé) | **Terminé, validé — commité et poussé (`b7930ce`)** | Cas JuliaC `extract_eclipps` : `extract_surf_from_eclipps` compilé, **0** erreur `--trim=safe` après spécialisation `Val(D)` de l'extraction (§11.16). Le binaire imprime exactement les lignes de Julia sur les quatre fixtures Eclipps (25 018 / 11 308 / 2 110 / 3 003 lignes). `Pkg.test()` 456/456. Limite : fixtures 3D uniquement, le patch 1D n'est pas couvert par le binaire. |
| J7 (`collection_append` StaticHDF5) | **Terminé, validé côté Julia ; JuliaC bloqué par un régressif Bcube** | Mode `r+` du backend StaticHDF5 (`open_file(READ_WRITE)`), ajout d'itérations, testset « collection append » + contrôle croisé HDF5.jl de l'ajout, cas `test/juliac/append_rectangle.jl`. Correctifs `--trim=safe` du chemin d'ajout 78 → **0** (§11.17). `Pkg.test()` 456/456, `test/static_hdf5` **79/79** (contrôles croisés désormais exécutés), `test/jld2` 3 + 1 broken. **Réserve** : la tête courante de `dev/juliac-trimming-mesh` casse `_var_on_vertices!` (`get_nodes` + `unaliascopy`), donc le cas J5 inchangé échoue à HEAD avec 84 erreurs ; les mesures JuliaC ont été faites avec une copie locale de Bcube portant le correctif d'une ligne. |
| J8 (doc, CI, nettoyage) | À faire | — |

### J0 — Socle : découpage cœur / backend (préalable à tout jalon) — TERMINÉ

Réalisé, et choix d'implémentation retenus (validés par revue utilisateur) :

- `using HDF5`/`using JLD2` retirés du module principal ; `HDF5`, `JLD2` en
  `[weakdeps]` + `[extensions]` (`Project.toml`). `cgns/CGNS.jl` ne dépend plus
  de HDF5.
- `string_to_enum` (`eval`) supprimé ; `enum_to_string` conservé.
- `src/cgns/Backend.jl` : `AbstractCGNSIoHandler` + contrat du handle
  (signatures handler-first, §5.1) + `check_backend_exclusivity`. **Aucun type
  concret de handler dans le cœur.**
- `hdf5_to_node`/`node_to_hdf5`/`read_data`/`is_cgns_node`/`read_cgns_file`
  au-dessus du contrat (`src/cgns/io.jl`), `handler` propagé.
- `src/hdf5/write.jl` → `src/cgns/encode.jl` (Bcube -> arbre via le contrat) ;
  `src/hdf5/read.jl` → `src/cgns/decode.jl` ; `eclipps_to_surf.jl` →
  `src/cgns/eclipps.jl`. `src/hdf5/common.jl` et `write.jl` supprimés,
  `get_cgns_base` déplacé dans `src/common.jl`.
- `src/jld2/*` → `ext/BcubeCGNSJLD2Ext/` ; `src/hdf5` HDF5 code →
  `ext/BcubeCGNSHDF5Ext/hdf5_ext.jl`.
- Extensions : `ext/BcubeCGNSHDF5Ext.jl` (module mince + `include`
  `hdf5_ext.jl`) déclare `HDF5IoHandler` + `HDF5_HANDLER` + `node_from_path` +
  toutes les méthodes du contrat (`::HDF5IoHandler`) +
  `Bcube._filename_to_handler`. `ext/BcubeCGNSJLD2Ext.jl` déclare
  `CGNSJLD2IoHandler` et inclut `jld2_common/read/write.jl`.
- Compatibilité tests : `CGNS.read_cgns_file(filename)` (1 arg) résout le
  handler via `Bcube._filename_to_handler` ; aucun call-site de test modifié.
- Validation : `using BcubeCGNS` sans HDF5 OK ; lecture `two-quads.cgns` -> 2
  cellules / 6 nœuds ; write roundtrip `rectangle_mesh(3,2)` ->
  `[1.0,2.0,5.0,3.0,4.0,6.0]` ; **447/447**.

Points d'attention pour la suite (issus de J0) :

- L'extension JLD2 est fonctionnelle au chargement ; son lecteur legacy
  (hors suite) a été réparé en J1 (`child_match` défini dans l'extension,
  `domainNames` fantôme retiré) mais reste non testé de bout en bout : écrire
  une fixture JLD2 CGNS-like demande des attributs sur des groupes, ce que
  JLD2 n'expose pas publiquement. Voir §6 J1.
- `__init__` de HDF5Ext fait `Base.get_extension(BcubeCGNS,
  :BcubeCGNSStaticHDF5Ext)` : inoffensif tant que l'extension StaticHDF5
  n'existe pas (renvoie `nothing`).
- Le prochain agent doit rester sur **Bcube 0.5.0 registry** pour J1/J2 afin de
  conserver les 447 assertions ; le passage à `dev/juliac-trimming-mesh`
  (réponse 16) est réalisé **en J3** et casse actuellement ~36
  tests via `exact_bc_faces`/`keys(mesh.bc_nodes)`/`Mesh` 10 champs/noms de
  bords `String` vs `Symbol` — inventaire puis arbitrage en J3.

### J1 — Extensions `BcubeCGNSHDF5Ext` et `BcubeCGNSJLD2Ext` (non compilables)

Objectif : parité fonctionnelle avec l'existant, dépendances faibles.

**État** : terminé. Tout le périmètre de J1 est livré :

- [x] Décision Bcube : **rester sur 0.5.0 registry jusqu'à J2** (choix de
      l'utilisateur). La bascule vers `dev/juliac-trimming-mesh` (réponse 16) et
      le réalignement des ~36 tests cassés par les changements d'API Bcube se
      font donc **en J3**, pas en J1/J2.
- [x] CI : un job par backend : `core` (cœur sans backend + garde-fou « pas de
      `using HDF5`/`JLD2` dans `src/` »), `test` (matrice `backend: [HDF5Ext]`,
      exécute `Pkg.test()`), `jld2` (`test/jld2/`, environnement sans HDF5).
- [x] Docstrings : une par fonction dans les deux extensions (contrat, helpers
      JLD2, stub d'écriture).
- [x] JLD2 : `child_match` défini dans l'extension (forme positionnelle + garde
      `nothing` dans `jld2_get_child`) et `domainNames` fantôme retiré de
      `jld2_read.jl` ; smoke test `test/jld2/runtests.jl` (3 pass, 1 broken
      marqué : writer stub non atteignable par dispatch).
- [x] Validation : suite complète = 447/447, checksums VTK inchangés.

Reste explicitement hors J1 (vers J2) :

- Le lecteur JLD2 reste du code legacy non testé de bout en bout : générer une
  fixture JLD2 CGNS-like demande d'écrire des attributs sur des groupes, ce que
  JLD2 n'expose pas publiquement. À traiter si/quand JLD2 entre au périmètre.
- Les tests backend StaticHDF5 (`test/static_hdf5/`) arrivent avec J2.

Déjà fait :

- `[weakdeps] HDF5`, `JLD2` ; `[extensions]` ; `using HDF5`/`using JLD2`
  uniquement dans les extensions.
- `BcubeCGNSHDF5Ext` : `HDF5IoHandler` + toutes les primitives HDF5 du contrat
  (dispatch `::HDF5IoHandler`, sans type piracy) ; `read_file`/`write_file` et
  `extract_surf_from_eclipps` vivent dans le cœur et pilotent le contrat.
- `BcubeCGNSJLD2Ext` : `CGNSJLD2IoHandler` ; lecture legacy ; `write_file`
  reste un stub `error("not implemented yet")` (réponse 6).
- `__init__` HDF5Ext : détection « HDF5 + StaticHDF5 » = erreur explicite.

### J2 — Extension `BcubeCGNSStaticHDF5Ext` (lecture + écriture, non compilée)

Objectif : un backend StaticHDF5 fonctionnel sous Julia standard, avant tout
cycle JuliaC.

**État** : terminé (commit `9994c7e`). Livré :

- `ext/BcubeCGNSStaticHDF5Ext.jl` + `ext/BcubeCGNSStaticHDF5Ext/static_hdf5_ext.jl`
  (portage du contrat HDF5 en lecture et écriture, au-dessus de `StaticHDF5.API`).
- `test/static_hdf5/` : environnement séparé (jamais `HDF5.jl` dans le même
  processus), arbre de référence de 13 fixtures (`reference_trees.sha1`),
  aller-retour d'écriture et test croisé HDF5.jl en sous-processus.
- Job CI `static_hdf5` (Linux) et `docs/statichdf5-proposals.md`.
- Validation annoncée au commit : 447/447 (suite HDF5, checksums VTK inchangés)
  et 50/50 (suite StaticHDF5 avec HDF5.jl disponible).

- **Pas de fork** (réponse 5). Les primitives manquantes sont écrites dans
  `ext/BcubeCGNSStaticHDF5Ext.jl` au-dessus de `StaticHDF5.API` :
  attribution/datatype chaîne fixe, `delete_object` local, création avec
  ordre des liens, `libversion`, format natif (§3.1).
- `collection_append` repoussé en J2 (réponse 8) puis repris comme jalon dédié
  J7 (décision 23). Tant que J7 n'est pas livré, `write_file` en mode `"w"`
  uniquement ; le mode append lève une erreur explicite si demandé.
- Tests statiques : lecture de toutes les fixtures et équivalence des arbres
  décodés avec HDF5.jl ; écriture puis relecture par HDF5.jl.
- Validation : jeu de tests dédié exécuté dans **un processus séparé**
  (jamais HDF5.jl dans le même processus).
- Livrable annexe : `docs/statichdf5-proposals.md` (propositions à gbaraldi).

### J3 — Bascule Bcube `dev/juliac-trimming-mesh` et inventaire des régressions

Objectif : adopter la branche Bcube qui rend le cœur compilable (réponse 16),
mesurer son impact sur les trois suites, et livrer la liste des régressions
**sans appliquer de correctif**.

**État** : terminé. Inventaire livré (368 pass / 2 fail / 36 erreurs), arbitrage
utilisateur appliqué, suites reverdies.

- Résolution : Bcube épinglé sur `rev = "dev/juliac-trimming-mesh"` dans
  `[sources]` (URL `https://github.com/bcube-project/Bcube.jl`), pour
  l'environnement racine, `test/Project.toml` et `test/static_hdf5/`. L'env
  `test/jld2` ne déclare pas Bcube (dépendance transitive) : la branche y arrive
  par le projet du paquet.
- Baseline : état `9994c7e` avec Bcube 0.5.0 registry (447/447 et 50/50).
- Inventaire : `keys(::Connectivity)` (35 erreurs), `boundary_nodes(::Mesh,
  ::Symbol)` (1), `@test_logs` pollués par le `depwarn` du constructeur legacy
  (2 échecs), plus casses latentes (`typeof(mesh)(10 champs)`, comparaisons
  `Symbol`, `keys(boundary_faces(mesh))`).
- Corrections (arbitrage utilisateur) :
  - `src/cgns/decode.jl` : construction `Mesh` par groupes nommés
    (`bc_nodes::Dict{String, Vector{Int}}`), plus de `bc_names` déprécié ;
    `exact_bc_faces` lit `Bcube.boundary_names(mesh)` et reconstruit via
    `Bcube.Mesh{D,S}(…, 11 champs)` ; comparaisons de noms en `String`.
  - `src/cgns/encode.jl` : boucle `enumerate(boundary_names(mesh))` +
    `boundary_nodes(mesh, position)`, plus de `Symbol`.
  - `ext/BcubeCGNSJLD2Ext/jld2_read.jl` : même construction nommée.
  - Tests : `boundary_names`/`boundary_nodes(mesh, "…")` et clés `String`.
- Sémantique retenue : les groupes de bord suivent l'ordre Bcube (noms triés au
  constructeur), plus l'ordre des enfants CGNS. Conséquence pour l'écriture :
  l'ordre des `BC_t` réécrits est alphabétique.
- Checksums VTK : aucun hash mis à jour ; 447/447 inchangé (AGENTS.md).
- Validation : HDF5 447/447 ; `test/static_hdf5` 41/41 (9 contrôles croisés
  HDF5.jl sautés faute d'environnement résoluble hors ligne) ; `test/jld2`
  3 pass + 1 broken (identique).

Points déjà identifiés dans le diff Bcube (v0.5.0 → `dev/juliac-trimming-mesh`,
`5f97d4b`), à confirmer par l'exécution :

- `Mesh` : 10 → 11 champs, ajout de `bc_names::Vector{BoundaryName}` ;
  `bc_nodes`/`bc_faces` deviennent des `Vector{Vector{Int}}` compactés en
  `Connectivity` (`pack_boundary_groups`).
- `BoundaryName = PaddedStaticString{…, 0x00}` ; `boundary_names(mesh)` renvoie
  des `String` (plus des `Symbol`).
- `src/cgns/decode.jl` : `keys(mesh.bc_nodes)` et reconstruction
  `typeof(mesh)(…)` à 10 champs.
- `src/cgns/encode.jl` : `zip(boundary_names(mesh), Bcube.boundary_nodes(mesh))`.
- Construction legacy `Mesh(...; bc_names=Dict{Int,String}, …)` toujours
  acceptée mais dépréciée (`Base.depwarn`) et trie les noms (`sort!(names)`),
  donc ordre des tags différent de l'ordre CGNS.

### J4 — Version compilable en lecture

- Cas de test compilables dans `test/` (réponse 9), pas d'exemples séparés :
  `@main`, `using StaticHDF5`, lecture d'une fixture, sortie de valeurs clés.
- Compilation `--trim=safe`, exécution, comparaison au résultat Julia
  (mesh, data, compteurs, valeurs clés) sur les fixtures de lecture.
- Workflow CI Linux (job séparé) qui vérifie la compilation.
- Critère de sortie : lire toutes les fixtures (mono-zone) depuis le binaire.

### J4 — plan d'exécution (ouvert le 15/12/2026)

État de départ : harnais `test/juliac/` écrit (Project.toml avec pins JLL,
`run.jl`, `cases.jl`, `report.jl`, trois cas `@main`), job CI Linux `juliac`
ajouté. Diagnostic complet en §11.6, expérience décisive en
§11.7. Les trois fixtures de J4 sont 2D : le chemin 2D suffit au critère de
sortie, mais chaque étape est écrite pour ne pas bloquer la 3D. Ces éléments
sont commités dans `7fd4bf8`, le contournement de `_build_faces!` dans
`f9ac303` (§11.12).

Les étapes se font **dans cet ordre**, en série (un processus Julia à la fois),
avec `jlfmt --inplace` sur tout fichier Julia modifié et **sans commit** avant
autorisation.

Pour itérer sans recompiler les trois cas, restreindre le pilote :
`BCUBECGNS_JULIAC_CASES=two_quads julia --startup-file=no test/juliac/run.jl`.
Le nombre d'erreurs de trimming est dans la ligne
`Trim verify finished with N errors` du log de compilation.

#### Étape 1 — `Node` typé par `Val(D)`

 - But : supprimer `Bcube.Node(::Vector)` (motif non inférable, `SVector{dim}`
   construit depuis une longueur runtime).
 - `src/cgns/decode.jl` : paramétrer `cgns_mesh_to_bcube_mesh(zoneCGNS, ::Val{D})`
   et `read_grid_coordinates(zone, ::Val{D}, …)` ; remplacer
   `Bcube.Node(zoneCGNS.coords[i, :])` par
   `Bcube.Node(SVector{D}(zoneCGNS.coords[i, :]))`. Propager `D` depuis
   `read_zone`, où `topodim` est déjà connu.
 - Critère : `Pkg.test()` 447/447, `test/static_hdf5/runtests.jl` 41/41
   (9 contrôles croisés sautés hors ligne), et
   `Base.return_types(cgns_mesh_to_bcube_mesh, (typeof(zoneCGNS), Val{2}))`
   qui renvoie un `Mesh{2,2,…}` concret.

#### Étape 2 — parcours d'arbre typé par label

 - But : le décodage ne doit plus itérer des `CGNSNode` abstraits (label en
   paramètre, enfants en `Vector{CGNSNode}` UnionAll), mais lire via des
   accesseurs dont le type de valeur est fixé par le label, comme prévu :
   un `DataArray_t` → `Float64`/`Int32`/`String` selon son type stocké.
 - `src/cgns/tree.jl` (ou un nouveau `src/cgns/accessors.jl`) : accesseurs
   concrets, par exemple `get_floats(node)::Vector{Float64}`,
   `get_ints(node)::Vector{Int32}`, `get_strings(node)::Vector{String}`,
   `child(::Val{L}, …)`, `children(::Val{L}, …)`, et un helper
   `value_as_float(node)` qui vérifie le type stocké avant conversion.
 - `src/cgns/decode.jl` : remplacer les `get_value(node)` polymorphes des
   boucles chaudes par ces accesseurs, en validant le label attendu
   (les erreurs doivent rester aussi explicites qu'aujourd'hui).
 - Critère : `Pkg.test()` 447/447 + `test/static_hdf5/runtests.jl` 41/41
   inchangés (aucun changement de comportement), et le nombre de `Error #`
   du cas 2D en `--trim=safe` qui baisse (journaliser le compte avant/après ;
   ces `Error #` sont listés dans les logs de `test/juliac/run.jl`).

#### Étape 3 — lecture de datasets sans `julia_type` runtime

 - But : `read_dataset`/`read_attribute` font aujourd'hui `T = julia_type(dt)`
   puis `Vector{T}(undef, …)` et `h5d_read(..., buffer)`, ce qui rend le retour
   `Any`.
 - `ext/BcubeCGNSStaticHDF5Ext/static_hdf5_ext.jl` : aiguiller sur
   `(h5t_get_class, h5t_get_size)` vers des lecteurs concrets
   (`read_float64`, `read_float32`, `read_int32`, `read_int64`, `read_string`,
   `read_bytes`), chacun avec un tampon de type fixe. Le comportement public
   (formes, réordonnancement `reversed_dimensions`, tableaux à 1 élément pour
   les scalaires, `read_data` qui réinterprète `C1`) doit rester identique.
 - Critère : `test/static_hdf5/runtests.jl` 41/41 ; `Base.return_types` de
   `read_cgns_dataset`/`read_cgns_attribute` renvoie une `Union` de types
   concrets (plus `Any`).

#### Étape 4 — `read_file` : dispatch `Val(D)` et noms de bord

 - `src/cgns/io.jl` : après lecture de `CGNSBase_t` (dimensions
   `CellDimension`/`PhysicalDimension`), aiguiller une seule fois :
   `dim == 2 ? _read_file(handler, path, Val(2)) : …` (idem 1 et 3), toute la
   suite s'exécutant dans la fonction `Val`-typée. C'est la forme validée par
   l'expérience §11.7.
 - `src/cgns/decode.jl:1383` (`exact_bc_faces`) :
   `names = collect(Bcube.boundary_names(mesh))` → `Vector{String}` construit
   par position (voir §11.8), et non plus le tuple Bcube.
 - `test/juliac/cases.jl` : remplacer `enumerate(Bcube.boundary_names(mesh))`
   par `String(mesh.bc_names[i])` sur `1:Bcube.nboundaries(mesh)`
   (ou l'accesseur retenu en §11.8).
 - Critère : `test/juliac/run.jl` vert — les trois binaires sortent exactement
   les lignes de la référence Julia.

État au 18/12/2026 : étapes 1 à 5 faites (commits `7fd4bf8` et `f9ac303`). Mesures
à HEAD : `Pkg.test()` 452/452, `test/static_hdf5` 41/41 (9 sautés), `test/jld2`
3 + 1 broken, `test/juliac` 0 erreur `--trim=safe` sur les trois cas (21/22/26
lignes identiques). Deux préalables locaux : (1) `Pkg.resolve()` dans chaque
environnement, car un manifest périmé garde le Bcube registry, dont
`boundary_names` renvoie des `Symbol` et casse `encode.jl` ; (2) sous Windows
`JULIA_LOAD_PATH` se sépare par `;`, donc la forme `"@:@stdlib"` de `run.jl`
(forme POSIX) fait échouer `using Pkg` dans les sous-processus — CI Linux non
concernée. Les artifacts `XML2_jll` et `JuliaC` demandent un accès réseau
(proxy `http://proxy.onera:80` en local). Étape 6 : voir §11.13.

#### Étape 5 — validation complète et verdict

 - `jlfmt --inplace` sur tous les fichiers Julia touchés.
 - `Pkg.test()` 447/447 (Julia 1.13.4, branche Bcube épinglée).
 - `test/static_hdf5/runtests.jl` 41/41 (9 sautés hors ligne).
 - `test/jld2/runtests.jl` 3 pass + 1 broken.
 - `julia --startup-file=no test/juliac/run.jl` vert sur les trois cas.
 - Vérifier qu'aucun checksum VTK ni fixture LFS n'a bougé
   (`git status`, `git diff --stat`).
 - Fait le 18/12/2026 : `Pkg.test()` 452/452, `test/static_hdf5` 41/41 (9 sautés),
   `test/jld2` 3 + 1 broken, `test/juliac` vert (`two_quads` 21 lignes,
   `mixed_quads_tris` 22, `structured_2d` 26), aucun checksum VTK modifié.
 - Verdict : lecture J4 validée à HEAD. Commits déjà faits et poussés (§0).

#### Étape 6 — contrôle de conformité (hypothèse §11.11)

 - But : refuser par une erreur explicite une zone non conforme, au lieu de
   produire des connectivités de bord silencieusement fausses.
 - `src/cgns/decode.jl` : comptage des faces de cellules par ensemble de nœuds
   (au plus deux cellules par face) et vérification qu'aucune face à une seule
   cellule n'est laissée hors des groupes de bord ; messages d'erreur explicites,
   et dispatch par type de cellule pour ne pas réintroduire d'appels non résolus
   sous `--trim=safe`.
 - Blocage mesuré (18/12/2026, §11.13) : la règle « toute face à une seule
   cellule doit appartenir à un groupe de bord » rejette 7 fixtures sur 9
   (deux-quads 5 faces non taguées, mixed-quads-tris 4, structured-1d 1,
   structured-2d 6, structured-3d 14, poly-cubes 8, naca12-eclipps-structured
   7 178) : les fichiers réels ne taguent qu'une partie de leur bord. Le critère
   « fixtures de J4 vertes » est incompatible avec la règle telle quelle.
 - Décision (18/12/2026) : option (a). `check_conforming_faces` (decode.jl)
   refuse une face revendiquée par plus de deux cellules ; les bords
   partiellement tagués restent acceptés. Détail et limites en §11.14.
 - Critère atteint le 18/12/2026 : `Pkg.test()` 456/456 (4 tests ajoutés),
   fixtures vertes (aucune n'est rejetée), test négatif en mémoire (trois
   triangles sur une même arête) qui lève `non-conforming zone`, JuliaC
   0 erreur `--trim=safe` sur les trois cas (21/22/26 lignes).

Pièges à ne pas réintroduire : ne jamais charger `HDF5.jl` dans le même
processus que `StaticHDF5` (le binaire ne doit embarquer que `StaticHDF5`) ;
`test/static_hdf5/` doit être instancié séparément ; Julia 1.13.x + JuliaC
0.3.12 ; la rev Bcube est mobile (noter le commit résolu si besoin) ; en local,
`binutils` 2.30 exige `JULIA_CC="gcc -fuse-ld=gold"` pour le link (détail
§11.6), ce qui ne concerne pas la CI.

### J5 — Version compilable en écriture

- Inclure `write_file` (sans `collection_append`).
- Validation : binaire écrit un CGNS, relu par Julia + HDF5.jl hors binaire
  et comparé à la référence.
- Checksums VTK : un seul jeu tant que les sorties sont identiques (réponse 10).

État au 18/12/2026 : **fait, non commité**. Cas `test/juliac/write_rectangle.jl`
(mesh `rectangle_mesh(3, 2)`, un champ `Temperature` P1 sur les nœuds, itération
1) : 32 erreurs `--trim=safe` au premier essai, **0** après la refonte du writer
décrite en §11.15. Le pilote `run.jl` traite désormais deux familles de cas
(`ALL_CASES` en lecture, `ALL_WRITE_CASES` en écriture) ; pour un cas d'écriture,
Julia et le binaire écrivent chacun leur fichier, `compare_write.jl` les décode
dans un troisième processus et compare les arbres (`tree_dump.jl`, 152 lignes
identiques). `collection_append` reste hors périmètre de J5 et devient le jalon
J7 (décision 23).
La lisibilité HDF5.jl d'un fichier écrit par StaticHDF5 est déjà couverte par le
testset « cross-backend on-disk format » de `test/static_hdf5` ; elle n'est pas
rejouée depuis le binaire (HDF5.jl ne peut pas être chargé dans un processus qui
charge StaticHDF5).

### J6 — `extract_surf_from_eclipps` compilable

Objectif : ajouter un cas JuliaC d'extraction Eclipps et amener la vérification
`--trim=safe` à 0 erreur, sans changer le comportement de l'extraction.

Réalisé (18/12/2026) : `--trim=safe` **0 erreur**, binaire produit et sorties
identiques à Julia sur les quatre fixtures VTK. Détail des correctifs en §11.16.
L'ouverture du fichier était déjà sur le contrat du cœur depuis J0
(`open_cgns_file` / `hdf5_to_node` / `close_cgns_file` dans un `finally`).

- [x] Entrée « handler-first » : `extract_surf_from_eclipps(handler, filepath,
      bcnames; verbose, timestep, geometric_order)` dans `src/cgns/eclipps.jl`,
      sur le modèle de
      `read_cgns_file(handler, filename)` / `read_file_dim(handler, path, Val(D))`.
      La méthode publique à deux arguments résout le handler par
      `Bcube._filename_to_handler` puis délègue : c'est ce `Val` construit depuis
      un `Symbol` runtime que `--trim=safe` refuse (même raison que pour
      `read_file`/`write_file`, §11.8).
- [x] Entrée spécialisée `extract_surf_from_eclipps_dim(handler, filepath,
      bcnames, ::Val{D})` : **vérifie** que la base est de dimension `D` au lieu
      de choisir une branche à l'exécution, puis appelle
      `extract_eclipps_tree_dim`. `extract_eclipps_tree` conserve la sélection
      runtime (`Val(2)`/`Val(3)`) pour l'API non compilée.
- [x] Ordre géométrique déclaré : `geometric_order` est transmis à
      `cgns_mesh_to_bcube_mesh`, comme `Bcube.read_file`. C'est lui qui fixe le
      type de cellule du patch dans le binaire (`Val(1)` pour les fixtures).
- [x] Extraction partagée du dump : `test/juliac/cases.jl` garde `dump_case`
      (lecture complète) et expose `dump_mesh(mesh, data)`, réutilisé par
      `dump_eclipps` (patch de surface : mêmes compteurs, coordonnées, types de
      cellules, connectivité, indices absolus, groupes de bord, données triées).
- [x] Cas `test/juliac/extract_eclipps.jl` : `@main` prenant le fichier et le nom
      de BC en arguments, `using StaticHDF5` pour charger l'extension, appel
      `extract_surf_from_eclipps_dim(HANDLER, path, bcname, Val(3);
      geometric_order = Val(1))` puis `dump_eclipps`.
- [x] Pilote `run.jl` : troisième famille de cas (`ECLIPPS_CASE` +
      `ALL_ECLIPPS_CASES`, deux arguments passés au binaire et à la référence
      Julia) ; `with_compiled` compile **une fois** et rappelle le binaire par
      fixture ; `BCUBECGNS_JULIAC_CASES=extract_eclipps` sélectionne la famille
      comme les deux autres.
- [x] Corriger les erreurs `--trim=safe` révélées (§11.16) sans modifier les
      valeurs produites.
- [x] `jlfmt --inplace` sur les fichiers touchés.

Validation :

- `test/juliac/run.jl` (`BCUBECGNS_JULIAC_CASES=extract_eclipps`) : le binaire
  imprime exactement les lignes de Julia pour les quatre fixtures VTK acceptées
  — `naca12-eclipps-unstructured` / `WALL` (25 018 lignes),
  `naca12-eclipps-structured` / `WALL1` (11 308),
  `RG-15-eclipps-unstructured` / `AEROFOIL` (2 110),
  `naca12-eclipps-unstructured-multielts` / `WALL` (3 003).
- `Pkg.test()` 456/456 (dont `test_reader_eclipps.jl`), inchangé.

Limite assumée : les fixtures Eclipps sont toutes des zones 3D, donc le binaire
déclare `Val(3)` et ne couvre que le patch 2D. Le patch 1D (zone 2D) n'a aucune
fixture ; il reste couvert par la spécialisation `Val(D)` commune et par les
tests unitaires, mais pas par le cas compilé.

### J7 — `collection_append` avec le backend StaticHDF5

Objectif : rendre `Bcube.write_file(...; collection_append = true)` fonctionnel
et compilable avec `StaticHDF5`, donc lever la décision 8 sur le mode `r+`.

Réalisé (18/12/2026) : le backend StaticHDF5 accepte `:rw`, l'ajout d'itération
est couvert par `test/static_hdf5` (79/79, contrôles croisés HDF5.jl exécutés) et
le cas JuliaC `append_rectangle` passe à **0** erreur `--trim=safe`, avec un
fichier identique à celui de Julia. Détail des correctifs en §11.17.
**Blocage amont indépendant du dépôt** : la tête courante de
`dev/juliac-trimming-mesh` rend `Bcube._var_on_vertices!` non compilable
(`get_nodes(mesh, ::SubArray)` → `unaliascopy`), ce qui casse aussi le cas J5
inchangé (84 erreurs à HEAD `cccce52`). Les mesures JuliaC ont été faites avec
une copie locale de Bcube portant le correctif d'une ligne ; à rejouer tel quel
quand la branche Bcube sera corrigée (§11.17).

État de départ :

- `src/cgns/encode.jl` implémente déjà tout le chemin : `write_file` ouvre le
  fichier par `open_cgns_file(handler, basename; mode = :rw)`, puis
  `append_to_cgns_file` relit `BaseIterativeData`, crée ou complète
  `FlowSolution#<it>` et met à jour `ZoneIterativeData` via les primitives du
  contrat (`get_cgns_child`, `get_cgns_data_value`, `delete_cgns_dataset`,
  `write_cgns_dataset`, `append_cgns_data`).
- `BcubeCGNSHDF5Ext` accepte `:rw` (`h5open(path, "r+")`) et c'est couvert par
  `test/test_write.jl` (écriture itération 1 puis ajout itération 2).
- `BcubeCGNSStaticHDF5Ext` refuse explicitement `:rw` (décision 8,
  `static_hdf5_ext.jl`) ; `StaticHDF5.open_file(path, READ_WRITE)` existe déjà
  côté amont, mais aucune primitive du contrat n'a encore été exercée sur un
  fichier existant (suppression/recréation de dataset, lecture d'attributs,
  ordre des liens).
- JLD2 reste hors périmètre (`write_file` est un stub, décision 6).

Étapes :

- [x] `ext/BcubeCGNSStaticHDF5Ext/static_hdf5_ext.jl` : `mode = :rw` ouvre par
      `StaticHDF5.open_file(String(path), StaticHDF5.READ_WRITE)`, tout autre
      mode lève une erreur explicite ; en-tête du fichier mis à jour. Rien à
      ajouter dans `docs/statichdf5-proposals.md` : `READ_WRITE` existe en amont.
- [x] Contrat en mise à jour vérifié sans nouvelle signature :
      `list_cgns_members` en `H5_INDEX_CRT_ORDER` sur un fichier rouvert,
      `read_cgns_attribute` après réouverture, `delete_cgns_dataset` puis
      réécriture de `" data"`. Aucune primitive n'a manqué côté extension.
- [x] Tests `test/static_hdf5/runtests.jl` : testset « collection append »
      (itération 1 écrite, fichier rouvert en `:rw`, itération 2 ajoutée, deux
      `FlowSolution` relues avec `TimeValues`/`IterationValues`/
      `FlowSolutionPointers`, types `R8`/`I4` et ordre des nœuds vérifiés) et
      phase (d) du testset « cross-backend on-disk format » qui rejoue le
      contrôle croisé HDF5.jl sur les deux fichiers ajoutés.
- [x] Cas JuliaC `test/juliac/append_rectangle.jl` (`write_file(..., 1)` puis
      `write_file(..., 2; collection_append = true)`, relecture et dump des deux
      itérations) ; `run.jl` gagne une famille `ALL_APPEND_CASES` et un helper
      `compare_written_case` partagé avec J5 (même comparaison binaire vs Julia
      et même décodage des deux fichiers par `compare_write.jl`).
- [x] `jlfmt --inplace`, suites complètes, `--trim=safe` 0 erreur sur tous les
      cas **une fois le correctif Bcube appliqué localement** (§11.17).

Critère de sortie : `collection_append = true` réussit sur les deux backends
HDF5, la suite StaticHDF5 couvre l'ajout d'itération, le binaire compilé écrit
un fichier identique à celui de Julia, checksums VTK inchangés.

Validation mesurée (18/12/2026) : `Pkg.test()` 456/456, `test/static_hdf5`
79/79 (contrôles croisés exécutés, ajout compris), `test/jld2` 3 + 1 broken,
`append_rectangle` 56 lignes de dump identiques et 165 lignes d'arbre
identiques entre le binaire et Julia. Checksums VTK inchangés (aucun test
d'écriture VTK modifié).

Points d'attention :

- Ne pas toucher à la garde d'exclusivité des backends (`__init__` de
  `BcubeCGNSHDF5Ext`, décision 3) : un binaire n'embarque qu'un backend.
- `update_mesh = true` reste non implémenté (assert dans `encode.jl`) et hors
  périmètre du jalon.
- L'ajout d'itération réécrit des datasets complets : le test doit vérifier que
  types (`R8`/`I4`), tailles et ordre des nœuds restent ceux de l'écriture
  initiale. C'était faux pour `BaseIterativeData/" data"`, réécrit en `I8` par
  `length` : corrigé en `Int32` (§11.17).
- Un dataset réécrit est supprimé puis recréé (`update_cgns_data`), donc son lien
  passe en fin d'ordre de création, dans les deux backends : le test fige cet
  ordre plutôt que de le « corriger ».
- Un fichier externe sans index d'ordre de création retombe sur l'ordre des noms
  (§11.4) : le documenter, ne pas le « corriger » dans ce jalon.

### J8 — Documentation, CI et nettoyage

- `docs/reader-coverage.md`, `docs/juliac.md`, `test/assets/README.md`,
  `docs/statichdf5-proposals.md`.
- CI : jobs séparés HDF5 (toutes plateformes), JLD2, StaticHDF5 (Linux),
  JuliaC (Linux).
- Suppression des fichiers de plan à la toute fin (sur autorisation).

## 7. Risques et atténuations

| Risque | Probabilité | Atténuation |
| --- | --- | --- |
| Compléments StaticHDF5 plus lourds que prévu | Moyenne | Wrappers `API` déjà présents, implémentation locale dans l'extension |
| Les deux `libhdf5` chargées ensemble | Moyenne | Un backend par projet, tests en processus séparés, erreur explicite |
| JuliaC ne résout pas l'extension | Moyenne | Prototype rapide en J4 |
| Code dynamique détecté par `--trim=safe` | Moyenne | Correction itérative des avertissements |
| Ordre des liens modifié sans `track_order` | Moyenne | `h5p_set_link_creation_order` déjà dans StaticHDF5 `API` |
| Checksums VTK divergents selon le backend | Moyenne | Un seul jeu ; second jeu seulement si divergence constatée |
| `write_object` et `reverse!(dims)` sur tableaux non contigus | Faible | Test croisé écriture StaticHDF5 / lecture HDF5.jl |

## 8. Ce qui est hors périmètre

- Multizone, domaines multiples.
- Format CGNS ADF (v2).
- Entrées/sorties parallèles (MPI).
- Écriture des grid-motion et connectivités (état actuel).
- `update_mesh = true` (mise à jour du maillage lors d'un append).
- `write_file` JLD2 (stub conservé).

`collection_append` StaticHDF5 n'est plus hors périmètre : il devient le jalon
J7 (décision 23).

## 9. Historique des décisions (recherche et options écartées)

Toutes les questions de conception sont tranchées ; §0bis en donne la synthèse.
Cette section conserve la trace de la recherche et des options écartées.

### 9.1 Tests par backend — décision

Option **(A)** retenue. Le paquet `StaticHDF5` n'apparaît **pas** dans
`test/Project.toml` principal ; `HDF5.jl` ne doit jamais être chargé dans un
processus qui charge `BcubeCGNSStaticHDF5Ext`.

Structure cible :

```
test/
  Project.toml            # Bcube, BcubeVTK, HDF5, ... (inchangé)
  runtests.jl             # suite HDF5 actuelle (inchangé)
  static_hdf5/
    Project.toml          # deps principales SANS HDF5 (StaticHDF5 via [sources] ou extras)
    runtests.jl           # suite backend StaticHDF5
  juliac/
    Project.toml          # StaticHDF5, Bcube, BcubeCGNS (path)
    run.jl                # pilote : compilation + comparaison
    <cas>.jl              # quelques cas représentatifs
```

Les fichiers de test existants (`test_reader_semantics.jl`, etc.) sont
réutilisés dans `static_hdf5/runtests.jl` par `include` relatif, sans
duplication. La différence est l'absence de `HDF5.jl` et l'usage de
`BcubeCGNSStaticHDF5IoHandler` explicite.

Cas JuliaC (représentatifs, pas exhaustifs) :

- lecture mono-zone (`two-quads.cgns`) ;
- lecture MIXED (`mixed-quads-tris.cgns`) ;
- lecture structurée 2D (`structured-2d.cgns`) ;
- écriture (J5, à ajouter après ce jalon) ;
- extraction Eclipps (`extract_surf_from_eclipps`, J6).

Le pilote compare des sorties textuelles canoniques (nombre de cellules,
indices, valeurs clés, connectivités) avec le résultat Julia, comme
`test/juliac/run.jl` de Bcube.

Déclencheur CI : les jobs StaticHDF5 et JuliaC utilisent la même condition
que le job actuel (sur les PR vers `main`, à chaque push).

### 9.2 Ce que font les autres packages (recherche)

| Paquet | Approche observée |
| --- | --- |
| `Bcube.jl` (`dev/juliac-trimming-mesh`) | Un seul `test/Project.toml`, `test/runtests.jl` standard + un dossier `test/juliac/` dédié contenant **son propre `Project.toml`** et un pilote `run.jl` qui installe JuliaC dans un projet temporaire, compile chaque script de cas, exécute le binaire et compare. La CI lance `julia --startup-file=no test/juliac/run.jl`. |
| `HDF5.jl` | Un seul `test/Project.toml`. Un `runtests.jl` unique inclut des fichiers par domaine et **aiguille par détection** : `if HDF5.has_ros3(); include("ros3.jl"); end`, `if HDF5.API.h5_get_libversion() >= v"1.12"; ...`. Les cas MPI sont dans `mpio.jl`, inclus seulement si MPI est fourni. Pas de second environnement. |
| `BcubeGmsh.jl` / `BcubeVTK.jl` | Un seul `test/Project.toml` et un `runtests.jl` unique. |

Constat : la convention dominante est un seul environnement de test et un
`runtests.jl` qui bascule par condition d'environnement. Le cas StaticHDF5
est particulier (interdiction de co-charger `HDF5.jl`), ce qui justifie un
environnement séparé comme `test/juliac/` dans Bcube.

Options écartées :

- (B) condition `ENV["BCUBE_CGNS_BACKEND_STATIC"]` dans le `runtests.jl`
  unique : rien n'empêche HDF5.jl d'être chargé ; fragile.
- (C) duplication des fichiers de test dans `test/static_hdf5/` :
  maintenance dédoublée, rejetée au profit de l'`include` relatif.

## 10. Propositions futures à soumettre à StaticHDF5.jl

Liste à compléter au fil des jalons, remise à gbaraldi en fin de chantier. Le
détail vérifié (révision installée, impact, contournements) est dans
[`docs/statichdf5-proposals.md`](statichdf5-proposals.md).

- Accès aux attributs : `create_attribute`, `read_attribute`, `has_attribute`,
  `delete_attribute` (chaîne fixe et typée).
- `fixed_string_datatype(n)`.
- `delete_object(obj, name)` / remplacement de lien.
- `create_file`/`create_group` avec ordre des liens (`track_order`).
- `libversion()` et accesseurs du format natif des flottants.
- `do`-block `open_file(..., f)` pour éviter les fuites d'identifiants.



## 11. Journal technique

Notes issues du travail, à garder au-delà du plan.

### 11.1 `" hdf5version"` : message d'information seulement

Le dataset racine `" hdf5version"` vaut `"HDF5 Version $(major).$(minor).$(patch)"`
d'après `cgns_libversion(handler)` (`cgns_libversion()` lit `H5get_libversion()`).
Les deux backends lisent la **même** libhdf5 liée par `HDF5_jll`, donc la valeur
est identique dans un environnement donné. Elle n'est pas un invariant du format :
`StaticHDF5` ne déclare que `HDF5_jll = "1"` alors que `HDF5.jl` épingle sa propre
version de `HDF5_jll`, et le test croisé écriture/lecture s'exécute de toute façon
dans deux environnements. Les tests comparent donc les arbres CGNS (qui excluent
`" hdf5version"` et `" format"`), plus les attributs et le type/taille de chaque
dataset, jamais le contenu de ce dataset.

### 11.2 `" format"` dépend d'un test d'identité de datatype

`cgns_native_float_format` renvoie `IEEE_*` si `H5T_NATIVE_FLOAT` est identique à
un datatype IEEE prédéfini, sinon `NATIVE_<precision>`. Avec `HDF5_jll` 2.x,
`H5T_NATIVE_FLOAT == H5T_IEEE_F32LE` est **faux**, donc les deux backends écrivent
`NATIVE_32`. L'extension `StaticHDF5` en est un portage littéral pour que les deux
écritures restent identiques (`test/static_hdf5/` le vérifie).

### 11.3 Pièges de `StaticHDF5.API` rencontrés

- `h5l_iterate(f, group, idx_type, order, idx = 0)` : le défaut de `idx` a été
  corrigé dans la révision utilisée (il valait l'**enum** `H5_ITER_INC`, qu'un
  `Ref{hsize_t}` ne sait pas convertir) ; sur une révision plus ancienne, passer
  `0` explicitement.
- `H5I_UNINIT` n'est pas exposé ; utiliser une valeur sentinelle explicite (`0`).
- `H5P_CRT_ORDER_*` doit être posé sur la **GCPL de chaque groupe** (et la FCPL du
  fichier), pas seulement sur le fichier : sinon `H5Literate` en
  `H5_INDEX_CRT_ORDER` échoue (« no creation order index to query »).
- `StaticHDF5.write_object` écrit les tableaux de `String` en chaînes
  **variables** : insuffisant pour CGNS, d'où `fixed_string_datatype` (proposition
  §10).

### 11.4 L'ordre de lecture HDF5.jl exige lien **et** attribut

`HDF5.jl` ne lit en ordre de création que si le groupe suit *à la fois* l'ordre de
création des liens et celui des attributs (`HDF5.get_track_order`). Le défaut
HDF5 est liens seuls (`H5P_CRT_ORDER_TRACKED` sans
`H5P_CRT_ORDER_INDEXED`) ; l'écriture initiale de l'extension l'utilisait, donc
`HDF5.jl` relisait les enfants en ordre de nom alors que `StaticHDF5`, en
`H5_INDEX_CRT_ORDER`, les relisait en ordre de création : même contenu, digests
différents. `set_track_order!` (GCPL du fichier **et** de chaque groupe) pose
désormais `H5P_SET_LINK_CREATION_ORDER | H5P_SET_ATTR_CREATION_ORDER`, et les
fichiers produits sont relus dans le même ordre par les deux backends.

Point à retenir : `H5Literate` en `H5_INDEX_CRT_ORDER` **n'échoue pas** sur un
groupe non indexé et retombe silencieusement sur l'ordre de nom ; c'est
l'inverse qui se serait produit côté HDF5.jl (qui, lui, échoue). Les fixtures du
dépôt, écrites par d'autres outils avec l'indexation des liens seuls, sont donc
relues dans des ordres différents.


### 11.5 API `Mesh` de Bcube (`dev/juliac-trimming-mesh`) : groupes de bord

- `Mesh` ajoute `bc_names::Vector{BoundaryName}`. Contrairement à l'apparence
  « vecteur de vecteurs », `bc_nodes` et `bc_faces` sont **compactés en
  `Connectivity`** par le constructeur haut niveau (`pack_boundary_groups`) :
  l'indexation et l'itération rendent des vues par groupe, mais `keys` n'existe
  pas.
- Accès publics : `boundary_names(mesh)` → `Vector{String}`,
  `boundary_nodes(mesh[, position | name])`,
  `boundary_faces(mesh[, position | name])`, `boundary_index(mesh, name)`,
  `nboundaries(mesh)`. Plus de `Symbol`.
- `build_mesh` trie les noms (`sort!(names)`) : l'ordre des groupes est
  alphabétique, pas l'ordre des enfants CGNS.
- Construction non dépréciée :
  `Mesh(nodes, celltypes, c2n; bc_nodes = Dict{String, Vector{Int}}, …)`.
  L'ancien `bc_names::Dict{Int, String}` émet un `depwarn` qui pollue
  `@test_logs`.
- Reconstruction d'un mesh existant :
  `Mesh{D, S}(nodes, entities, connectivities, bc_names, bc_nodes, bc_faces,
  absoluteNodeIndices, absoluteCellIndices, metadata, backend)`.


### 11.6 J4 : ce que `--trim=safe` refuse réellement (15/12/2026)

 Mesures faites avec Julia 1.13.3 et 1.13.4, JuliaC 0.3.12, branche
 `dev/juliac-static-hdf5` à `7f981c1` + harnais `test/juliac/`.

 - Commande de référence : `julia --startup-file=no test/juliac/run.jl`
   (compile `two_quads`, `mixed_quads_tris`, `structured_2d` en
   `--trim=safe`, exécute et compare au résultat Julia).
 - Résultat : le mode Julia des trois cas est correct (dump canonique conforme
   aux fixtures), mais **`--trim=safe` échoue avec 178 erreurs**, identiques
   sur 1.13.3 et 1.13.4. Répartition :
   - 14 erreurs venant des JLL ;
   - 164 erreurs venant du décodage.

#### Cause 1 — JLL `LazyJLLWrappers` (14 erreurs, contournable)

 - Chaîne : `StaticHDF5 -> HDF5_jll 1.14.6+0 -> MPICH_jll -> Hwloc_jll ->
   XML2_jll -> Libiconv_jll`. Ni `BcubeCGNS` ni `Bcube` ne déclarent de JLL.
 - Le resolver choisit `XML2_jll 2.15.6` et `Libiconv_jll 1.18.1`, construits
   avec `LazyJLLWrappers`. Leur `__init__` passe par
   `Libdl.dlopen(::LazyLibrary)`, dont `string(getfield(ll, :path)::Any)`
   n'est pas inférable ; `juliac-trim-base.jl` ne surcharge pas ce chemin sur
   Julia 1.13.x. `HDF5_jll 2.x` dépend toujours de `MPICH_jll` : changer de
   majeure ne supprime pas la chaîne.
 - Contournement validé : déclarer `XML2_jll` et `Libiconv_jll` dans
   `test/juliac/Project.toml` (`[deps]` + `[compat] < 2.15` / `< 1.18.1`)
   résout `2.14.4` / `1.18.0` (`JLLWrappers`) et supprime ces 14 erreurs.
   C'est appliqué dans le harnais. Après pins, la même compilation
   `--trim=safe` ne rend plus que **164 erreurs, toutes issues du décodage**
   (aucune trace de `XML2_jll`/`Libiconv_jll` dans la vérification).
 - En mode `--trim=unsafe-warn`, la compilation aboutit mais le binaire meurt au
   démarrage dans `Libiconv_jll.__init__` (`MethodError:
   string(::LazyLibraryPath)`), code supprimé par le trimming. `unsafe` n'est
   donc pas une solution tant que les JLL lazy sont résolues.
 - Piège local (hors CI) : binutils 2.30 ne lit pas `libgcc.a` de Julia
   (sections debug compressées) et le link échoue. Contournement :
   `JULIA_CC="gcc -fuse-ld=gold"`. Ubuntu-latest n'est pas concerné.

#### Cause 2 — décodage non inférable (164 erreurs, structurelle)

 Mesures `Base.return_types` sur le backend StaticHDF5 :

 - `read_cgns_attribute(handler, handle, path, name)` → `Any` ;
 - `read_cgns_dataset(handler, handle, path)` → `Any` (dans l'extension,
   `T = julia_type(datatype)` puis `Vector{T}` et `h5d_read(..., buffer)` avec
   `T` runtime) ;
 - `hdf5_to_node(handler, handle, path)` →
   `CGNSNode{_A, _B, <:AbstractArray{T, N}}` ; le conteneur d'enfants n'est pas
   connu, donc toute itération rend un `CGNSNode` abstrait ;
 - `read_cgns_file(handler, path)` → `Any` ;
 - `Bcube.read_file(handler, path)` →
   `NamedTuple{(:mesh, :data, :refState), <:Tuple{Any, …, Any}}`.

 Trois verrous, par ordre de profondeur :

 1. **Arbre génériquement typé.** `CGNSNode{L,V,C}` porte le label en paramètre
    et le conteneur d'enfants est un `Vector{CGNSNode}` (UnionAll) : aucun
    parcours générique d'arbre n'est inférable. C'est le prix du modèle
    « arbre en mémoire » et la raison pour laquelle Bcube a exclu ses IO du
    périmètre de trimming.
 2. **`Mesh{D,S}` dépend de valeurs runtime** (dimensions lues dans le fichier,
    composition des types de cellules). `cgns_mesh_to_bcube_mesh` construit un
    `Mesh` concret à l'exécution mais son type n'est pas une fonction des types
    d'entrée. Un `Union` de dimensions ne suffit pas : les paramètres de
    `Mesh` incluent aussi le `NamedTuple` d'entités.
 3. **Lecture des datasets pilotée par type runtime** dans l'extension
    (`julia_type`, `Vector{T}`, `h5a_read`/`h5d_read`), qui pourrait être
    remplacée par un `switch` sur (classe, taille) avec des tampons concrets,
    mais ne règle ni 1 ni 2.

 Conclusion J4 : `--trim=safe` exige que **tous** les appels atteignables soient
 résolus statiquement. Les mesures ci-dessus ont d'abord suggéré qu'un lecteur
 générique ne pouvait pas l'être. L'expérience du §11.7 corrige ce point : le
 `Mesh{D,S}` n'est pas le verrou, et 0 erreur est atteignable en 2D. Les verrous
 réels sont (a) le parcours d'arbre typé par label, (b) la lecture de datasets
 pilotée par `julia_type` runtime, (c) la conversion des noms de bord, (d) en
 3D, la construction de `Node` à partir d'un `Vector` de longueur runtime.

### 11.7 J4 : expérience « gros if » sur la dimension (15/12/2026)

 Objectif : vérifier l'hypothèse « `Mesh{D,S}` n'empêche pas le trimming si on
 dispatche la dimension lue au runtime sur un `Val` ». Script jetable
 `/tmp/trimtest/dimcase.jl`, projet `test/juliac/`, JuliaC 0.3.12,
 `--trim=safe`, `JULIA_CC="gcc -fuse-ld=gold"` (voir §11.6).

 Forme testée, identique au contrat visé : lire la dimension (ici `ARGS`, dans
 le lecteur `CGNSBase_t`), puis

 ```julia
 dim == 2 || error(...)   # un `if`/`elseif` par dimension supportée
 dump(Val(2))             # tout le travail dans une fonction Val-typée
 ```

 avec `build_mesh(::Val{2}) = rectangle_mesh(2, 2)` et un dump complet
 (`ncells`, `nnodes`, `nboundaries`, noms/nœuds/faces de bord, types de
 cellules, `c2n`, indices absolus).

 Résultats mesurés :

 | variante | erreurs `--trim=safe` | origine |
 |---|---|---|
 | 1D/2D/3D en `if`/`elseif` | 46 | 100 % branche 3D (`hexa_mesh`, `Mesh{3, 3}`) |
 | 2D seul, `boundary_names(mesh)` (tuple) | 18 | `boundary_names(::Mesh)::Any` |
 | 2D seul, `boundary_names(mesh, i)` | 8 | `String(collect(codeunits(name)))` |
 | 2D seul, `String(mesh.bc_names[i])` | **0** | — |

 Le binaire obtenu en 2D s'exécute et sa sortie est **identique ligne à ligne**
 à celle de Julia (comparaison `diff` sur 18 lignes).

 Conclusions :

 1. Le `Mesh{D,S}` n'est pas un obstacle : dans une fonction `Val(2)`-typée, le
    type `Mesh{2, 2, …}` est entièrement concret et tous les accesseurs utilisés
    par le cœur (`nboundaries`, `boundary_names(mesh, i)`, `boundary_nodes`,
    `boundary_faces`, `cells`, `get_nodes`, `get_coords`,
    `get_absolute_*_indices`, `connectivities_indices`) sont inférables. Le
    « gros `if` » sur la dimension fonctionne.
 2. `Bcube.boundary_names(mesh)` (le tuple complet) est le seul accesseur non
    inférable, parce que `boundary_name_as_string` fait
    `String(collect(codeunits(name)))` sur un `Tuple` de longueur runtime.
    `String(name)` (StaticStrings) donne le même texte sans dispatch dynamique.
 3. En 3D, les 46 erreurs viennent des générateurs de Bcube
    (`hexa_mesh` appelle `Node(::Vector{Float64})`, qui construit un
    `SVector{dim}` de dimension runtime) et de la construction de `Mesh{3, 3}`.
    Le même schéma se retrouve dans `cgns_mesh_to_bcube_mesh`
    (`Bcube.Node(zoneCGNS.coords[i, :])`) : il faudra construire
    `Node(SVector{D}(...))` avec `D` en paramètre de type.
 4. Restent à traiter pour un lecteur générique en `--trim=safe` : typage de
    l'arbre par label (§11.6 cause 2, point 1), lecture de datasets sans
    `julia_type` runtime (point 3), et le `Val(D)` propagé jusqu'à la
    construction des `Node` (point 2 ci-dessus).

 Coût mesuré d'une compilation `--trim=safe` d'un cas 2D : ~35 s après
 précompilation, contre ~2 min pour un échec complet de vérification.

### 11.8 Le cas `Bcube.boundary_names(mesh)` (15/12/2026)

 Où ça casse, précisément (Bcube `dev/juliac-trimming-mesh`, `src/mesh/mesh.jl`) :

 ```julia
 boundary_name_as_string(name::BoundaryName) = String(collect(UInt8, codeunits(name)))  # ligne 505
 boundary_names(mesh::Mesh) = map(boundary_name_as_string, Tuple(mesh.bc_names))        # ligne 507
 boundary_names(mesh::Mesh, position::Integer) = boundary_name_as_string(mesh.bc_names[position])
 ```

 Deux problèmes de typage, pas de logique :

 1. `BoundaryName` est un `StaticStrings.PaddedStaticString{32, 0x00}` dont le
    champ `data` est un tuple de **longueur runtime** : pour `"xmax"` c'est un
    `NTuple{4, UInt8}`, pas un `NTuple{32, UInt8}` (les octets de remplissage ne
    sont pas stockés). Donc `codeunits(name)::Tuple` et
    `collect(UInt8, ::Tuple)` est un appel dynamique que `--trim=safe` refuse.
 2. `Tuple(mesh.bc_names)` a aussi une longueur runtime, donc
    `boundary_names(mesh)` est inféré `Any` et `map` dessus reste dynamique,
    même après avoir corrigé le point 1.

 Mesures : `Base.return_types(boundary_names, (Mesh{2,2,…},))` → `Any` ;
 `Base.return_types(boundary_names, (Mesh{2,2,…}, Int))` → `String` (bonne
 nouvelle), mais 8 erreurs de trim subsistent à cause du point 1 ;
 `String(name)` (conversion fournie par StaticStrings, qui passe par
 `Ref(Tuple(...))` + `unsafe_string`) donne 0 erreur et le même texte.

 Recommandation, du moins intrusif au plus propre :

 1. **BcubeCGNS seulement** (suffit pour J4) : ne plus appeler
    `boundary_names(mesh)` (le tuple). Construire le `Vector{String}` voulu par
    position : `String[String(mesh.bc_names[i]) for i in 1:Bcube.nboundaries(mesh)]`,
    ou passer par `Bcube.boundary_names(mesh, i)` une fois le point 1 corrigé.
    Deux sites seulement sont concernés : `src/cgns/decode.jl:1383`
    (`exact_bc_faces`) et `test/juliac/cases.jl:46` ; `src/cgns/encode.jl:522`
    utilise déjà `enumerate(boundary_names(mesh))` et a donc la position sous la
    main.
 2. **Bcube, correctif d'une ligne** (à proposer en amont) :
    `boundary_name_as_string(name) = String(name)`. Sans effet de bord observé,
    supprime le dispatch dynamique, rend l'accesseur par position utilisable
    tel quel. C'est ce qu'il faut faire si on veut que `boundary_names(mesh, i)`
    soit le point d'entrée unique.
 3. **Bcube, ajout non cassant** (si un accesseur homogène est souhaité) : une
    fonction dédiée renvoyant un `Vector{String}` inferable (par exemple
    `boundary_name_list(mesh)::Vector{String}`), sans toucher au type de retour
    de `boundary_names(mesh)` (qui reste un tuple pour les utilisateurs). À
    décider avec Bcube plutôt que de casser l'API existante.

 Pour J4, l'option 1 suffit et n'exige aucune modification de Bcube ; l'option 2
 est recommandée si le cœur doit s'appuyer sur `boundary_names(mesh, i)`.

 Décision retenue (15/12/2026) : **option 1**, appliquée dans BcubeCGNS
 (`exact_bc_faces` et `cases.jl` construisent les noms par position). Aucun
 correctif `boundary_names` n'est demandé à Bcube pour J4.

### 11.9 `_build_faces!` de Bcube : correctif amont (option B, 16/12/2026)

 Les 28 sites « unresolved call » de la première vérification complète ne
 venaient pas de BcubeCGNS mais de `Bcube._build_faces!`, atteint par
 `cgns_mesh_to_bcube_mesh` dès qu'une zone a des sections mixtes
 (`celltypes::Vector{Union{Tetra4_t, Pyra5_t, …}}`).

 Cause exacte : `_build_faces!` était correct au niveau des *types* mais sa
 boucle interne appelait `f2n_from_c2n(::AbstractEntityType, ::AbstractVector)`,
 dont le type de retour est `Tuple{Vararg{SArray}}` quand le type de cellule est
 une `Union`. Tout ce qui suivait (`enumerate`, `Set`, `haskey`, `convert`)
 devenait donc dynamique. Le correctif conserve la géométrie de Bcube
 (`faces2nodes`, `facetypes`, `f2n_from_c2n`) et ne rend statique que la boucle :

 1. `struct _FaceBuilder{T, FT}` regroupe les accumulateurs (`dict_faces`,
    `c2f`, `f2c`, `f2n`, `face_types`) au lieu de cinq locales éparses ;
 2. `_add_cell_faces!(builder, cell, c2n, icell)` reconstruit les faces à partir
    du *tuple* de nœuds de la cellule
    (`f2n_from_c2n(cell, ntuple(k -> c2n[k], Val(nnodes(cell))))`) : chaque
    taille de face vient alors du type de `cell`, donc `facetypes(cell)[j]` et
    `collect(f2n)` restent concrets ;
 3. `@generated _build_face_indices!` déroule, pour chaque membre de
    `Base.uniontypes(E)`, un `if _c isa $U … continue end` : c'est le seul moyen
    d'obtenir un appel *statiquement* dispatché sans réécrire à la main la liste
    des types de cellules (une chaîne de `isa` écrite à la main serait de nouveau
    inférée comme un appel dynamique, et une liste manuelle se désynchronise) ;
 4. `_build_faces!` se réduit à l'assemblage des quatre connectivités.

 Numérotation préservée par construction : les faces restent parcourues cellule
 par cellule, dans l'ordre `faces2nodes`, et une face partagée appartient
 toujours à la première cellule qui la rencontre.

 Validation :

 | vérification | résultat |
 |---|---|
 | comparaison avec l'ancien algorithme (`/tmp/probe_faces_new.jl`) | identique (types de faces, `c2f`/`f2n`/`f2c`, offsets) sur `rectangle_mesh` **et** sur un maillage mixte Quad4+Tri3 |
 | `test/juliac/run.jl` de Bcube (branche de base) | échoue : 2 erreurs `--trim=safe`, `f2n_from_c2n` via `_build_faces!` |
 | même cas avec le correctif | 0 erreur, sortie binaire identique à Julia |
 | `test/juliac/mesh.jl` (fixtures `small_mixed_mesh`, `mixed_arity_mesh`) | vert |
 | suites `test/mesh/*` de Bcube | 412/412 |

 Branche : `dev/trim-safe-mixed-cell-faces`, dérivée de
 `dev/juliac-trimming-mesh` (dépôt local
 `~/julia-workspace/Bcube-build-boundary-faces.jl`). Les fixtures ajoutées à
 `test/juliac/` couvrent les deux cas de mélange : même arité (Quad4+Tri3, arêtes
 partagées) et arités différentes (Tetra4+Pyra5).

 **Mise à jour du 16/12/2026 (soir).** La branche amont a remplacé ce correctif
 par une version simplifiée (`3d468a4`, « Simplify face construction for
 conforming meshes ») : `src/mesh/mesh.jl` revient à la version de base et seule
 `f2n_from_c2n(…, ::AbstractVector)` est réécrite (`map` + `SVector`). Effet
 mesuré sur le lecteur : **16 erreurs `--trim=safe`** sur `two_quads` comme sur
 `mixed_quads_tris`, toutes dans `_build_faces!` ; la sonde de Bcube, elle, reste
 à 0 erreur (ses fixtures n'utilisent que deux types de cellules, donc le
 découpage d'union de Julia s'applique, contrairement aux alias à 7/5 membres du
 lecteur). La simplification apporte par ailleurs deux choses à garder :
 `facetypes(::Type{Tetra10_t})` corrigé (3 → 4 faces, `BoundsError` sinon) et des
 fixtures plus exigeantes. Détail et recommandations : `§11.11` et le rapport
 `RAPPORT_BUILD_FACES_TRIM.md` du dépôt Bcube.

 **Mise à jour du 18/12/2026.** Résolu côté BcubeCGNS, sans dépendre de la
 version amont : les unions de types de cellules sont découpées par ordre
 géométrique (§11.12), donc `_build_faces!` ne voit plus que des unions de 2 à
 4 membres et le découpage d'union de Julia s'applique même avec la version
 simplifiée (`3d468a4`). Mesures à HEAD : 0 erreur `--trim=safe` sur les trois
 cas.

### 11.10 J4 : lecteur `@main` compilable (16/12/2026)

 Après le correctif amont, la vérification `--trim=safe` des trois cas
 (`two_quads`, `mixed_quads_tris`, `structured_2d`) est passée de 124 à 0 erreur.
 Les causes restantes étaient toutes dans BcubeCGNS, et quatre familles de
 correctifs ont suffi.

 1. **Message `println` sur `Base.stdout`** (`compute_space_dim`) : `println(x)`
    se résout en `print(stdout::IO, …)`, or `Base.stdout` est typé `IO` de façon
    abstraite. `compute_space_dim` réimplémente donc localement la cascade de
    Bcube (`_compute_space_dim`) avec `println(Core.stdout, msg)` — même texte,
    appel concret. C'était le seul appel à Bcube resté non inférable.
 2. **`Union{Nothing, CGNSNode}` non rétréci** : `get_child(…; required = true)`
    lève bien sur absence, mais son type de retour reste une `Union`, donc la
    branche `nothing` est compilée et appelle `get_children(::Nothing)`, qui n'a
    pas de méthode (`read_grid_coordinates`, `read_bc_selection`). Un garde
    explicite (`isnothing(x) && error(…)`) rétrécit le type. Pour
    `read_bc_selection`, le prédicat est remplacé par un ensemble de labels
    (`get_child_from_labels`, nouveau dans `searching.jl`) : une fermeture
    arrivant par un appel à mots-clés est inférée comme `Function` abstrait.
 3. **Variables encagées (`Core.Box`)** dans `_read_bc_struct` : `points` y était
    assigné dans trois branches *et* lu par les fermetures des compréhensions ;
    Julia l'encage, et toute lecture devient `Any` (d'où `Generator`, `Filter`,
    `first`, `iterate`, `all`, `<=` non résolus). Correctif : une variable par
    branche (`vertex_points`, `edge_points`, `face_points`), `normal` calculé par
    une fonction dédiée (`_structured_bc_axis`) pour rester un `Int` (et non
    `Union{Nothing, Int}`), et extraction du calcul de coin dans
    `_corner_vertex_index` pour que la fermeture `ntuple` ne capture plus les
    variables de boucle.
 4. **Formes génériques dynamiques** : `sort!(unique(vcat(faces...)))` dans
    `match_poly_cell` (`vcat` sur un splat de longueur runtime ⇒ `Vector{Any}`),
    `sum(points)/length(points)` sur un `Vector{Vector{Float64}}` (⇒
    `reduce_empty(::Type{Vector{Float64}})`) et
    `cgns_entity_to_bcube_entity(code)` avec `code` runtime (⇒ `Union` de 15
    entités, donc `faces2nodes` et le backtracking dynamiques). Correctifs :
    `sorted_unique_nodes`, accumulation explicite du centre, et
    `_match_poly_shell(faces, vertices, ::Val{code}, …)` appelé quatre fois avec
    des `Val` littéraux. `_recursive_parse` construit aussi son
    `Dict{String,Any}` par boucle explicite (une compréhension passait par
    `grow_to!`/`Pair` dynamiques).

 Résultat (`test/juliac/run.jl`, JuliaC 0.3.12, `--trim=safe`, Julia 1.13.4) :

 | cas | erreurs | sortie compilée vs Julia |
 |---|---|---|
 | `two_quads` | 0 | 21 lignes identiques |
 | `mixed_quads_tris` | 0 | 22 lignes identiques |
 | `structured_2d` | 0 | 26 lignes identiques |

 Rappel de méthode : `Base.return_types` et `code_typed(…; optimize = true)` sur
 la fonction visée suffisent à localiser une valeur inférée `Any` (les
 `Core.getfield(…, :contents)` sur un `Core.Box` trahissent l'encagement) ; une
 compilation JuliaC complète ne sert qu'à confirmer.

#### 11.10.1 Régressions révélées par la validation complète

La suite `Pkg.test()` a montré que trois contrats implicites du décodeur avaient
été perdus en rendant le code inférable. Ils ont été rétablis à la source, pas
en assouplissant les tests :

 1. **`NumberOfZones` strict** (`validate_zone_activation`) : le passage de
    `get_value` (valeur brute) à `get_ints` (promotion + aplatissement) faisait
    accepter un tableau réel, booléen ou matriciel (`[1.0, 1.0]`, `[true, true]`,
    `[1 1]`). Le genre et le rang stockés sont de nouveau vérifiés sur la valeur
    brute (`Vector{Int32}`/`Int64`/`Int`) avant la conversion.
 2. **`C1` à trois dimensions** (`read_data`) : `extract_strings` n'accepte plus
    qu'une `Matrix{UInt8}` (retour concret), mais le writer écrit
    `ZonePointers` en `(32, 1, nsteps)` (SIDS, axe de pas explicite). Nouvelle
    `extract_string_matrix(::Array{UInt8,3})` qui replie l'axe de pas dans les
    colonnes puis restaure `(n, nsteps)` : la matrice de chaînes attendue par
    `get_string_matrix` est préservée, avec un type concret.
 3. **Appel ECLIPPS et BC absentes** (`extract_eclipps_tree`,
    `_cgns_mesh_to_bcube_mesh`) : `cgns_mesh_to_bcube_mesh` n'existe plus qu'en
    version `(zoneCGNS, ::Val{D})`, donc l'extraction ECLIPPS dispatch sur la
    dimension de la facette (`Val(2)` pour une zone 3D, `Val(1)` pour une zone
    2D), et une zone sans aucun enregistrement de BC (`bcs === nothing`) est
    normalisée en `boundary_records_empty()` avant `mesh_with_boundaries` : le
    type de `Mesh` décodé reste indépendant du contenu du fichier.

Validation finale (Julia 1.13.4, Bcube local `dev/trim-safe-mixed-cell-faces`) :
`Pkg.test()` 447/447, `test/static_hdf5` 41/41 (9 contrôles croisés sautés hors
ligne), `test/jld2` 3 + 1 broken (inchangé), et le contrôle `--trim=safe` des
trois cas de `test/juliac/` reste à 0 erreur avec sortie identique.

### 11.11 Hypothèse de maillage conforme (16/12/2026)

**Règle retenue : BcubeCGNS ne lit que des maillages conformes. Un fichier non
conforme est refusé par une erreur explicite.** L'hypothèse porte sur le cœur du
lecteur (construction du `Mesh`), donc sur toutes les entrées : fichiers CGNS,
patchs ECLIPPS et futur chemin d'écriture.

Définition : une zone est conforme si deux cellules partagent soit une face
entière — même ensemble de nœuds, donc même type de face — soit rien. Aucune
face n'a plus de deux cellules adjacentes, et aucun nœud n'est « suspendu » sur
une face (pas de face de cellule fine recouvrant une partie d'une face de
cellule grossière).

Pourquoi l'hypothèse est nécessaire :

- `Bcube._build_faces!` identifie une face par l'ensemble de ses nœuds
  (`Set{f2n}`) et suppose donc que les deux cellules décrivent la face à
  l'identique. Hors conformité, l'interface produit **deux** faces distinctes,
  chacune avec une seule cellule : elles sont alors traitées comme des faces de
  bord, sans aucune erreur, et les connectivités `c2f`/`f2c` sont silencieusement
  fausses (faces de bord fantômes, flux mal assemblé, groupes de bord
  incohérents).
- Une face revendiquée par trois cellules ou plus écrase la cellule droite
  (`f2c` ne représente que deux cellules) : même conséquence, sans erreur.
- Les jalons suivants en héritent : écriture (J5), extraction ECLIPPS (J6) et
  tout consommateur Bcube (assemblage).

Contrôle à implémenter, dans `src/cgns/decode.jl` autour de
`_cgns_mesh_to_bcube_mesh` :

1. **comptage des faces de cellules par ensemble de nœuds.** Une passe sur
   `zoneCGNS.c2t`/`c2n` (via `Bcube.f2n_from_c2n`) construit
   `Dict{Set{Int}, Int}` ; toute face comptée plus de deux fois lève
   `error("non-conforming zone: face … shared by N cells")`.
2. **interface non appariée.** Après `mesh_with_boundaries`, toute face comptée
   une seule fois doit appartenir à un groupe de bord. Une face « extérieure »
   qu'aucun `BC_t` ne revendique est une interface non appariée (nœud suspendu)
   et lève la même erreur. Ce contrôle n'est possible que si la zone déclare des
   `BC_t` ; une zone sans aucun `BC_t` ne permet pas de distinguer un bord non
   tagué d'une interface non appariée, cas explicitement documenté comme
   supposant la conformité.

   **Abandonné le 18/12/2026** (option (a) retenue, §11.14) : mesuré inapplicable
   sur les fichiers réels (§11.13). Seul le point 1 est implémenté.
3. Le coût est celui d'une passe sur les faces de cellules, du même ordre que
   `_build_faces!` ; il peut être factorisé avec le comptage déjà fait pour
   dimensionner les connectivités. Comme il manipule les mêmes types de
   cellules, il doit être écrit avec la même contrainte d'inférence (dispatch
   par type de cellule), sans quoi il réintroduit à lui seul des appels non
   résolus sous `--trim=safe`.

Tests associés : les fixtures de J4 sont conformes (elles doivent le rester), et
un cas négatif construit **en mémoire** doit lever l'erreur. Cas proposé, un
maillage « en T » : un grand quadrangle dont l'arête inférieure porte un nœud
milieu, ce nœud étant partagé par deux petits quadrangles placés dessous. Le
grand quadrangle voit une face `(n1, n3)` tandis que les petits voient
`(n1, n2)` et `(n2, n3)` : aucune face n'est comptée deux fois, donc le point 1
ne déclenche pas, et c'est le point 2 — faces à une seule cellule qu'aucun
`BC_t` ne revendique — qui doit lever l'erreur.

Statut : hypothèse et contrôle décrits ici ; l'implémentation et son test sont
planifiés en « Étape 6 » du plan d'exécution J4 (§6). Deux points d'attention :

- l'hypothèse ne dispense **pas** du correctif d'inférence de `_build_faces!`
  (§11.9). Elle rend l'algorithme correct, pas compilable : la boucle actuelle
  ne tient que par le découpage d'union de Julia, plafonné à quatre membres,
  alors que le lecteur déclare sept types possibles en 2D (`CellEntity2D`) et
  cinq en 3D (`CellEntity3D`) ;
- la version simplifiée de `_build_faces!` actuellement sur la branche amont
  (`3d468a4`, `f2n_from_c2n` réécrit avec `map`) est validée par la sonde de
  Bcube (unions à deux membres seulement) mais **échoue sur le lecteur**
  (16 erreurs `--trim=safe` sur `two_quads` comme sur `mixed_quads_tris`). Le
  détail, les mesures et les options sont dans le rapport du dépôt Bcube
  (`RAPPORT_BUILD_FACES_TRIM.md`).

 **Mise à jour du 18/12/2026.** Le point 1 (face partagée par plus de deux
 cellules) reste implémentable tel quel. Le point 2, mesuré sur les fixtures,
 rejette la majorité des fichiers existants : voir §11.13. Le correctif
 d'inférence de `_build_faces!` n'est plus nécessaire côté amont grâce à §11.12.

### 11.12 Ordre géométrique des cellules : `_build_faces!` levé côté lecteur (18/12/2026)

 Commit `f9ac303`. Le blocage `_build_faces!` (§11.9) est levé dans BcubeCGNS,
 sans correctif amont. Cause : le nombre de membres de l'union de types de
 cellules (7 en 2D, 5 en 3D), au-delà de la limite de découpage d'union de
 Julia (4). Correctif : découper l'union par ordre géométrique.

- `src/common.jl` : `cgns_geometric_order(code)` classe les codes CGNS supportés
  en trois ordres (3/5/7/10/12/14/17 → 1, 4/6/8/9/11 → 2, 25/26 → 3),
  `cgns_cell_type(::Val{D}, ::Val{O})` donne l'union correspondante (2 à 4
  membres), `check_cgns_cell_order` vérifie l'homogénéité, et
  `cgns_cell_entities(codes, Val(D), ::Val{O}|nothing)` construit le `Vector{T}`
  typé (`nothing` déduit l'ordre du premier code).
- Effet : `_build_faces!` reçoit une union de 2 membres en 2D linéaire
  (`Tri3`/`Quad4`), 3 en 2D quadratique, 2 en 2D cubique, 4 en 3D linéaire
  (limite exacte de `MAX_UNION_SPLITTING`). Le découpage d'union s'applique donc
  et `f2n_from_c2n` redevient statique, y compris avec la version simplifiée
  `3d468a4` (`map` + `SVector`).
- Contrepartie assumée : une zone qui mélange plusieurs ordres géométriques
  (`Tri3`+`Quad8`, `Tri6`+`Tri9`, …) est refusée par `ArgumentError` ; les codes
  hors liste le sont aussi. Changement de comportement à documenter dans
  `docs/reader-coverage.md` (J8).
- Test : `test/test_reader_mixed.jl`, testset « Geometric order of selected
  cells » (éltypes attendus, refus des mélanges dans les deux sens, refus via
  `read_tree_dim(...; geometric_order = Val(2))`).
- Mesures à HEAD (Bcube v0.5.0, `f2n_from_c2n` simplifié) : `--trim=safe`
  0 erreur et sorties identiques (`two_quads` 21 lignes, `mixed_quads_tris` 22,
  `structured_2d` 26) ; `Pkg.test()` 452/452 ; `test/static_hdf5` 41/41 ;
  `test/jld2` 3 + 1 broken.

### 11.13 Bords partiellement tagués : mesure sur les fixtures (18/12/2026)

 La règle §11.11 point 2 (« toute face à une seule cellule doit appartenir à un
 groupe de bord ») suppose que les fichiers taguent tout leur bord. Mesure
 (faces extérieures non taguées) :

 | fixture | faces extérieures | non taguées |
 | --- | --- | --- |
 | `two-quads` | 6 | 5 |
 | `mixed-quads-tris` | 6 | 4 |
 | `structured-1d` | 2 | 1 |
 | `structured-2d` | 8 | 6 |
 | `structured-3d` | 16 | 14 |
 | `poly-cubes` | 10 | 8 |
 | `naca12-eclipps-structured` | 12 298 | 7 178 |
 | `rectangle_mesh` | 10 | 0 |
 | `naca12-eclipps-unstructured-multielts` | 121 600 | 0 |

 Conséquence : la règle telle quelle fait échouer 7 fixtures sur 9, dont les
 trois cas de J4. Un bord non tagué n'est pas distinguable d'une interface à
 nœud suspendu par simple comptage ; la détection fiable des nœuds suspendus
 demande un test géométrique (nœud d'une autre face dans l'intérieur relatif de
 la face), plus coûteux qu'une passe de comptage.

 Le point 1 (face partagée par plus de deux cellules) reste valable et bon
 marché. Décision à prendre : point 1 seul, point 1 + test géométrique, ou point
 2 derrière une option explicite. Aucun code de conformité n'est écrit avant
 arbitrage.

 Point 1 mesuré séparément (faces de cellules recomptées par ensemble de nœuds,
 `Bcube.f2n_from_c2n`) : aucune fixture ne partage une face entre plus de deux
 cellules (`max = 2` partout, jusqu'à 765 824 faces sur
 `naca12-eclipps-unstructured-multielts`). L'implémenter ne casse donc aucune
 fixture et ne coûte qu'une passe de comptage.

### 11.14 Contrôle de conformité retenu : option (a) (18/12/2026)

 Décision utilisateur : seul le point 1 de §11.11 est implémenté. Une zone dont
 une face est revendiquée par plus de deux cellules est refusée ; un bord
 partiellement tagué reste accepté, et un nœud suspendu n'est pas détecté.

- `src/cgns/decode.jl` : `check_conforming_faces(c2t, c2n)` fait une passe sur
  les faces de cellules et s'arrête dès qu'une face est vue trois fois
  (`_count_cell_faces!`). Clés `Vector{Int}` triées (une clé `Tuple` a une
  longueur runtime, refusée par `--trim=safe`). Appelé dans
  `_cgns_mesh_to_bcube_mesh` juste après `Bcube.Mesh(...)`, avant
  `mesh_with_boundaries`.
- Message : `non-conforming zone: face {1, 2} is shared by at least 3 cells`.
- Dispatch statique : `cgns_cell_entities` limite l'union à quatre membres au
  plus, donc `Bcube.f2n_from_c2n` reste spécialisé par type de cellule.
- Coût : une passe sur les faces de cellules et un dictionnaire de faces
  (~765 000 faces sur la plus grosse fixture), du même ordre que `_build_faces!`.
- Tests : `test/test_reader_mixed.jl`, testset « Non-conforming faces » : trois
  triangles partageant l'arête `{1, 2}`, avec contrôle positif sur deux
  triangles.
- Validation : `Pkg.test()` 456/456, checksums VTK inchangés ; `test/static_hdf5`
  41/41 ; `test/jld2` 3 + 1 broken ; `test/juliac` 0 erreur `--trim=safe` sur les
  trois cas (21/22/26 lignes).

Limites assumées et suites possibles :

- un nœud suspendu reste invisible : deux cellules voisines décrivent alors deux
  faces à une seule cellule, indistinguables d'un bord non tagué sans test
  géométrique (§11.13) ;
- le cas 3D linéaire utilise une union de quatre membres, à la limite du
  découpage d'union ; aucun cas JuliaC ne le couvre (les trois cas de J4 sont
  2D), pas plus que `_build_faces!` dans la même situation ;
- la restriction d'ordre géométrique (§11.12) reste à documenter dans
  `docs/reader-coverage.md` (J8).

### 11.15 J5 : writer `--trim=safe` (18/12/2026)

 Premier essai du cas d'écriture compilé : **32 erreurs** `--trim=safe`, toutes
 dans le chemin `write_file`. Après refonte : **0 erreur**, binaire produit et
 fichier identique à celui écrit par Julia.

Quatre causes, quatre correctifs :

1. `create_cgns_elements` indexait des `Dict{DataType, ...}` (`typeCount`,
   `conn`, `offset`) construits à partir de `union_types(...)`. Le hachage d'un
   objet `DataType` runtime n'est pas résoluble statiquement. Remplacé par des
   sections pilotées par des `Val` (`map(Val, union_types(...))`) : l'union de
   types de cellules est découpée (≤ 4 membres, §11.12), donc
   `count_cells_of_type`, `entity_section_name`, `cgns_element_code_of` et
   `section_connectivity` sont compilés par type. La connectivité vient de
   `Bcube.connectivities_indices(mesh, :c2n)` au lieu de `DomainIterator`.
2. `create_cgns_bcs` itérait `Bcube.boundary_names(mesh)`, un tuple de longueur
   runtime (élément `Any`) : tout devenait dynamique (nom, chemin, nœud).
   Remplacé par `String(mesh.bc_names[position])`, comme dans le lecteur
   (§11.8). Les chemins cessent d'être des `AnnotatedString`, ce qui supprime
   aussi les erreurs `Core.invoke_in_world` de `String(::SubString{AnnotatedString})`.
3. `bcube_entity_to_cgns_entity` faisait `BCUBE_ENTITY_TO_CGNS_ENTITY[T]`
   (`Dict{DataType, Int}`). Remplacé par une chaîne de méthodes
   `cgns_element_code(::Type{T})` ; le `Dict` reste pour la table inverse et le
   lecteur.
4. `verbose && println("...")` déclenchait un `print(::IO, ::String, ::String)`
   non résolu par le binding de `stdout`. Remplacé par
   `verbose && verbose_print("...")` (`print(Core.stdout, ...)`, même motif que
   `test/juliac/report.jl`).

Correctif lecteur associé : `validate_zone_activation` testait
`isnothing(node_NumberOfZones)`, ce qui laissait `numberOfZones` inféré
`Union{Nothing, Vector{Int}}` et compilait un `all(f, ::Nothing)` non résoluble ;
le test porte désormais sur `numberOfZones`. Le chemin n'était atteint que par un
fichier relu avec `timestep` explicite, d'où sa découverte en J5.

Harnais : `run.jl` sépare `ALL_CASES` (lecture) et `ALL_WRITE_CASES` (écriture),
extrait la compilation dans `compiled_output` et compare les fichiers produits
avec `compare_write.jl`. Deux pièges corrigés au passage : `ALL_WRITE_CASES`
doit être un tuple de `Pair` (`(("écriture" => "fichier"),)`, sinon la boucle
décompose la chaîne en caractères), et `vcat` sur deux tuples construit un
vecteur de tuples (utiliser une compréhension pour la liste des cas connus).
`JULIA_LOAD_PATH` est désormais assemblé avec le séparateur de la plateforme
(`;` sous Windows), ce qui rend `run.jl` utilisable hors Linux.

Limites : `collection_append` (réouverture d'un fichier existant) n'est pas
couvert par le cas compilé de J5 ; il devient le jalon J7 (décision 23). Le cas
écrit un seul champ nodaux P1 sur un maillage 2D de quadrangles.

### 11.16 J6 : extraction Eclipps `--trim=safe` (18/12/2026)

Premier passage du cas `extract_eclipps` : dix-neuf erreurs, toutes dans
`extract_eclipps_tree` et son dump. Après spécialisation et réécriture : **0
erreur**, binaire produit et sorties identiques à Julia sur les quatre fixtures.
Correctifs, par famille :

1. **Dimension runtime** : l'ancien corps lisait `topodim` puis choisissait
   `cgns_mesh_to_bcube_mesh(zoneCGNS, Val(2|3))` et `read_zone_unstr(...,
   topodim - 1, ...)`. Le patch devenait un `Union` de maillages 1D/2D et
   `Bcube.cells`/`connectivities_indices` n'étaient plus résolubles. Deux
   entrées coexistent désormais : `extract_eclipps_tree` lit la base et appelle
   `extract_eclipps_tree_dim(tree, Val(2|3), …)` (API non compilée), et
   `extract_surf_from_eclipps_dim(handler, path, bcnames, ::Val{D})` **vérifie**
   la dimension de la base puis appelle la même méthode typée (cas compilé).
   `D` traverse ensuite les tuples d'indices structurés, le patch
   (`Val(D - 1)`) et les sélections de jeux de données.
2. **Ordre géométrique** : `geometric_order` (comme `Bcube.read_file`) est
   transmis à `cgns_mesh_to_bcube_mesh`. Sans lui, le type de cellule du patch
   restait `Union{Bcube.Quad4_t, Bcube.Tri3_t}` et `nnodes`/`faces2nodes`
   redevenaient dynamiques ; le cas passe `Val(1)`.
3. `nnodes(cgns_entity_to_bcube_entity(code))` sur un `code` runtime construit
   l'union des quinze entités supportées, au-delà de la limite de découpage
   d'union : `select_eclipps_cells` utilise `eclipps_node_count(code)`, une
   chaîne de branches explicites (même motif que `_match_poly_shell`, §11.10).
4. `vcat(cells...)` déploie un vecteur de longueur runtime (`_apply_iterate`
   dynamique) : remplacé par `eclipps_concatenate`, boucle explicite avec
   `copyto!`. `Dict(id => i for …)` passait par `grow_to!`/`Pair` : remplacé par
   `eclipps_index_map`.
5. `get_value` renvoie `Any` ; les tests `eltype(a) <: Integer` /
   `isa AbstractArray` laissaient ensuite tout le corps abstrait.
   `eclipps_integer_array` et `eclipps_numeric_values` matchent les types stockés
   une seule fois. Le second **promeut en `Float64`** (`R4`/`I4`/`I8`), comme
   `get_floats` pour les coordonnées : la valeur numérique est inchangée et
   l'eltype des données devient unique.
6. Tuples d'indices structurés : `LinearIndices(Tuple(dims))[p...]`,
   `CartesianIndices` et `ntuple` sur une dimension runtime sont remplacés par
   les méthodes `::Val{D}` de `structured_bc_indices`, `linear_vertex_index`,
   `validate_structured_surface`, plus `linear_components` (inverse explicite par
   dimension) et `minimum_corner_linear_index` (clé de face structurée).
7. `filter(n -> …, get_children(zonebc; …))` : la fermeture et le résultat
   restaient abstraits ; boucle explicite sur un `Vector{CGNS.CGNSNode}`.
8. `read_ref_state` est inféré `Union{Nothing, Dict{String, Any}, Real, String,
   Array}` ; le `NamedTuple` retourné devenait donc abstrait et `dump_eclipps`
   n'était plus résoluble. L'union exacte (mesurée par
   `Core.Compiler.return_type`) est écrite sur la variable `refState`.
9. `eclipps_datasets` construisait `Dict{String, Dict{String, Bcube.MeshData}}` ;
   `get_values` restait donc un appel dynamique. Les dictionnaires utilisent
   maintenant `CGNSFieldData` (l'union concrète `MeshPointData{Float64}` /
   `MeshCellData{Float64}` du lecteur complet), sans changement visible : les
   tests vérifient `valtype(...) <: Bcube.MeshData`.
10. Harnais : `dump_eclipps(mesh, data, refState)` prend les trois champs
    séparément — le maillage est un `Union` sur la dimension d'espace (2D/3D) et
    JuliaC ne vérifie pas un appel dont le type d'argument contient cette
    union. `refState` n'est rapporté que par sa présence (dictionnaire
    hétérogène). `run.jl` compile une fois par cas (`with_compiled`) et rappelle
    le binaire par fixture ; au passage, les blocs `do` doivent déclarer leurs
    paramètres sur la ligne du `do` (`do executable, depot`), sinon la fermeture
    est créée sans argument.

Environnement local (Windows, hors CI) : aucun `gcc` dans le `PATH`. La
compilation a été validée avec le MinGW GCC 14.2.0 livré dans les artefacts
Julia (`…\.julia\artifacts\<hash>\extracted_files\mingw64\bin`, ajouté au `PATH`,
`JULIA_CC=gcc`) ; `-fuse-ld=gold` reste inutile avec ce binutils.

### 11.17 J7 : `collection_append` et `--trim=safe` (18/12/2026)

État de départ mesuré dans l'environnement local : à HEAD (`cccce52`), le cas
d'écriture **J5** (`write_rectangle`, fichier inchangé) échoue avec **84
erreurs** `--trim=safe`. Le dépôt n'y est pour rien : l'environnement local a été
ré-résolu le 18/12 à ~11 h et pointe désormais sur la **tête courante** de
`dev/juliac-trimming-mesh` (arbre `ff1a1174`), dont
`Bcube.get_nodes(mesh::Mesh, i) = view(mesh.nodes, i)` est appelé par
`_var_on_vertices!` avec une ligne de connectivité (`SubArray`), ce qui déclenche
un `invoke` non résoluble dans `Base.unaliascopy` (erreurs #1-#3, pile
`_var_on_vertices!` → `get_nodes` → `view`). Correctif amont d'une ligne
(`mesh.nodes[i]` au lieu de `view`, ou `SVector` dans `Connectivity.getindex`).
Toutes les mesures `--trim=safe` ci-dessous ont donc été faites avec une **copie
locale de Bcube portant ce correctif** (jamais dans le dépôt ni dans le depot
Julia) ; avec elle, `write_rectangle` et `append_rectangle` passent à **0
erreur**.

Correctifs du chemin d'ajout (`src/cgns/encode.jl`), mesurés de 78 → **0**
erreur une fois Bcube corrigé (le cas d'écriture compile aussi la branche
`collection_append` de `write_file`, d'où le recouvrement avec J5) :

1. `get_cgns_data_value` renvoyait `Union{String, Vector{Int8/Int32/Int64/
   Float32/Float64}}` : `it ∈ iterations`, `push!`, `length`, `zeros(eltype(...))`
   et `update_cgns_data` étaient tous dynamiques. Remplacé par deux lecteurs
   typés, `get_cgns_integer_data` (`I4`/`I8`, largeur **conservée**) et
   `get_cgns_real_data` (`R4`/`R8`), plus `read_c1_data` pour les pointeurs `C1`
   (qui préserve `(32, n)` et `(32, 1, n)` : renvoyer `Array{Int8,N} where N`
   laissait `size` et les affectations de tranches non résolues). L'attribut
   `type` est lu par `read_string_attribute` (nouvel `import` dans
   `src/BcubeCGNS.jl`), sinon l'interpolation du message d'erreur restait
   dynamique. `get_cgns_type_attr` devient inutile et est supprimé.
2. `new_data = zeros(eltype(data), ...)` dans `append_to_base_iterative_data` et
   `append_to_zone_iterative_data` : remplacé par `zeros(Int8, ...)` explicite
   (même motif que les lecteurs typés).
3. `verbose && println(...)` dans `append_to_cgns_file` (branche « pas
   d'itérative data ») : remplacé par `verbose_print`, comme en §11.15.
4. `update_cgns_data(bid, length(iterations))` écrivait un `Int` (`I8`) par-dessus
   le `I4` initial : le jeu `" data"` de `BaseIterativeData` changeait de type au
   premier ajout. Écrit désormais `Int32(length(iterations))`.

Backend StaticHDF5 (`ext/BcubeCGNSStaticHDF5Ext/static_hdf5_ext.jl`) : le mode
`:rw` ouvre par `StaticHDF5.open_file(path, READ_WRITE)` (déjà disponible en
amont) et tout autre mode lève une erreur explicite. Aucune primitive du contrat
n'a manqué : `list_cgns_members` en `H5_INDEX_CRT_ORDER`, `read_cgns_attribute`
et `delete_cgns_dataset` + `write_cgns_dataset` fonctionnent sur un fichier
rouvert (`H5Ldelete` puis `H5Dcreate` d'un dataset de même nom). Comme HDF5.jl
refuse de créer un dataset sur un nom existant (« object already exists »), le
cœur supprime toujours le lien avant d'écrire (`update_cgns_data`) : les deux
backends déplacent donc le lien recréé en fin d'ordre de création
(`BaseIterativeData/" data"` passe en dernier) et le test le vérifie
explicitement.

Contrôle croisé HDF5.jl (`test/static_hdf5/`) : deux défauts d'environnement
rendaient le testset « cross-backend on-disk format » systématiquement **sauté**
(il était donc annoncé « sauté hors ligne » depuis J2 alors qu'il échouait pour
une autre raison). `package_dir()` retirait trois `dirname` (au lieu de deux) et
pointait sur le parent du checkout — `Pkg.develop` échouait avec « could not find
project file » ; et `Pkg.add("Bcube")` résolvait la **release 0.5.0** du registre
au lieu de la branche, dont l'API `Mesh` diffère (l'écriture HDF5.jl échouait à
mi-parcours). Les deux copies (`BcubeCGNS` et `Bcube`) sont maintenant
`develop`ées depuis les répertoires que le processus parent a chargés, ce qui
permet aussi une résolution hors ligne.

Mesures finales (Julia 1.13.4, Windows) :

- `Pkg.test()` : **456/456**.
- `test/static_hdf5` : **79/79**, contrôles croisés HDF5.jl **exécutés** (dont
  l'ajout d'itération comparé backend contre backend : mêmes digests d'arbre).
- `test/jld2` : 3 pass + 1 broken (inchangé).
- Cas JuliaC (avec le correctif Bcube local) : `write_rectangle` **0** erreur et
  `append_rectangle` **0** erreur ; le binaire imprime exactement les lignes de
  Julia (56 lignes, deux itérations) et `compare_write.jl` décode les deux
  fichiers en **165 lignes identiques**.
- Sans le correctif Bcube : 84 erreurs (écriture) et 78 erreurs (ajout, dont les
  22 du chemin d'ajout propres à J7, désormais corrigées).
