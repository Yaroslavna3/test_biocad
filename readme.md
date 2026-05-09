# Подготовка лигандов для AutoDock Vina

Небольшой скрипт для конвертации молекул из SDF и SMILES в формат PDBQT, который нужен для AutoDock Vina.

Скрипт делает следующее:

- читает молекулы из `.sdf` и `.smi`;
- добавляет атомы водорода;
- если у молекулы нет нормальных 3D-координат, строит их через RDKit;
- немного оптимизирует геометрию через MMFF или UFF;
- готовит PDBQT через Meeko;
- сохраняет отдельный `.pdbqt` файл для каждого лиганда.

## Установка

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

На Windows:

```powershell
py -3 -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

## Примеры запуска

Для SDF:

```bash
python prepare_vina_ligands.py --sdf vina_data/example.sdf -o vina_output/sdf
```

Для SMILES:

```bash
python prepare_vina_ligands.py --smi vina_data/example.smi -o vina_output/smi
```

Можно передать несколько входных файлов:

```bash
python prepare_vina_ligands.py --sdf file1.sdf --smi file2.smi -o vina_output/all
```

Если в `.smi` файле нет строки заголовка, надо добавить параметр:

```bash
python prepare_vina_ligands.py --smi ligands.smi --no-smi-header -o vina_output/smi
```

Результат будет лежать в папке, указанной через `-o`.
