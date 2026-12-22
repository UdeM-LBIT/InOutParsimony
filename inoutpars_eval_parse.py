from collections import defaultdict

with open(
    "data/sim/inoutpars-out-go0.5-lo0.5-cgo1-cge2-clo1-cle1-temp0.txt"
) as data_file:
    data = data_file.read().split("\n\n")

time_by_size = defaultdict(list)
delta_by_setting = defaultdict(list)

for block in data:
    lines = block.splitlines()

    for line in lines:
        if line.startswith("inoutpars-sim"):
            parts = line.split("-")
            assert parts[3].startswith("ge")
            gain_ext = float(parts[3].removeprefix("ge"))
            assert parts[5].startswith("le")
            loss_ext = float(parts[5].removeprefix("le"))
        if line.startswith("total_time="):
            time = float(line.removeprefix("total_time="))
        elif line.startswith("families_count="):
            families_count = int(line.removeprefix("families_count="))
        elif line.startswith("total_delta="):
            total_delta = float(line.removeprefix("total_delta="))

    time_by_size[families_count].append(time)
    delta_by_setting[(gain_ext, loss_ext)].append(total_delta)

with open("data/sim/timings.csv", "w") as timings_file:
    print("families_count,time_seconds", file=timings_file)

    for size, timings in sorted(time_by_size.items()):
        print(f"{size},{sum(timings) / len(timings)}", file=timings_file)

with open("data/sim/deltas.csv", "w") as deltas_file:
    vals = (0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)
    print("gain_ext/loss_ext", *vals, sep=",", file=deltas_file)

    for gain_ext in vals:
        row = []

        for loss_ext in vals:
            if (gain_ext, loss_ext) in delta_by_setting:
                cell_deltas = delta_by_setting[(gain_ext, loss_ext)]
                row.append(sum(cell_deltas) / len(cell_deltas))
            else:
                row.append(-1)

        print(gain_ext, ",".join(map(str, row)), sep=",", file=deltas_file)

# print(time_by_size)
# print(delta_by_setting)
