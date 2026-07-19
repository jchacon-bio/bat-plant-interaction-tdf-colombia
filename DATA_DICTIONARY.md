# Data Dictionary

File: `data/matrix_interaction.xlsx`

Sheet: `Hoja1`

| Column | Description |
| --- | --- |
| `N-ARTICULO` | Source article or record code. |
| `REFERENCIA` | Bibliographic reference for the record. |
| `CLASE` | Bat taxonomic class. |
| `ORDEN` | Bat taxonomic order. |
| `FAMILIA` | Bat family. |
| `GENERO` | Bat genus. |
| `ESPECIE` | Bat species. |
| `ESPECIE ABREVIADA` | Abbreviated bat species name used in network analyses. |
| `DEPARTAMENTO` | Colombian department where the interaction/locality was recorded. |
| `MUNICIPIO` | Colombian municipality where the interaction/locality was recorded. |
| `LOCALIDAD` | Sampling locality or site name. |
| `LATITUD` | Latitude as reported in the source dataset. |
| `LONGITUD` | Longitude as reported in the source dataset. |
| `FAMILIA` | Plant family. |
| `GENERO` | Plant genus. |
| `ESPECIE` | Plant species or morphospecies. |

Note: The spreadsheet has repeated column names for bat and plant taxonomy (`FAMILIA`, `GENERO`, `ESPECIE`). When importing the data into statistical software, rename these fields to avoid ambiguity, for example `bat_family`, `bat_genus`, `bat_species`, `plant_family`, `plant_genus`, and `plant_species`.
