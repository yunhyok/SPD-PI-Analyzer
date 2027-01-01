"""Write a board of boards.py as Cadence/Sigrity SPD text for SPD PI Analyzer.

Metal layers are 1 um thick so that the program sees the dielectric thicknesses of the 3-D model
(its via lengths run between layer centres). `sigma` is the copper conductivity; 1e12 S/m stands for
the perfect conductor of the 3-D model.
"""


def to_spd(board, sigma=1e12, thickness="1u"):
    layers, gaps = board["layers"], board["gaps"]
    out = [".Package $Board"]
    for k, layer in enumerate(layers):
        if not layer.get("copper"):
            continue
        out.append(f".Shape S{k}")
        for sign, shapes in (("+", layer["copper"]), ("-", layer.get("holes", []))):
            for i, s in enumerate(shapes):
                body = " ".join(f"{v:g}mm" for v in s[1:])
                out.append(f"{'Box' if s[0] == 'box' else 'Circle'}{k}{sign == '-' and 'h' or 'c'}{i}::{layer['net']}{sign} {body}")
        out.append(".EndShape")
    for k, layer in enumerate(layers):
        shape = f" Shape = S{k}" if layer.get("copper") else ""
        out.append(f"Signal${layer['name']} Thickness = {thickness} Material = Cu{shape}")
        if k < len(gaps):
            out.append(f"Medium$D{k} Thickness = {gaps[k]:g}mm Material = FR4")
    radii = sorted({via["r"] for via in board.get("vias", [])})
    for r in radii:
        out += [f".PadStackDef V{radii.index(r)} {r * 1000:g}u 0u Material = Cu", ".EndPadStackDef"]
    node, pin = 0, {}
    for i, via in enumerate(board.get("vias", [])):
        ids = []
        for stop in via["stops"]:
            node += 1
            ids.append(f"Node{node}")
            out.append(f"Node{node}::{via['net']} X = {via['x']:g}mm Y = {via['y']:g}mm Layer = Signal${stop}")
        pin[via["x"], via["y"]] = f"{ids[0]}::{via['net']}"
        for j, (a, b) in enumerate(zip(ids, ids[1:])):
            out.append(f"Via{i}_{j}::{via['net']} UpperNode = {a} LowerNode = {b} PadStack = V{radii.index(via['r'])}")
    ports = [".Port"]
    for i, port in enumerate(board["ports"]):
        if port["kind"] == "top":
            plus, minus = pin[tuple(port["p"])], pin[tuple(port["n"])]
        else:
            nets = {layer["name"]: layer["net"] for layer in layers}
            names = []
            for end in (port["from"], port["to"]):
                node += 1
                names.append(f"Node{node}::{nets[end]}")
                out.append(f"Node{node}::{nets[end]} X = {port['x']:g}mm Y = {port['y']:g}mm Layer = Signal${end}")
            plus, minus = names
        ports.append(f"P{i + 1} PositiveTerminal $Board.{plus} NegativeTerminal $Board.{minus}")
    out += [".EndPackage", ".Material", ".MetalModel Cu", f"20 {sigma:g}", ".EndMetalModel", ".DielectricModel FR4",
            f"1000 {board['er']:g} {board['tand']:g}", ".EndDielectricModel", ".EndMaterial"]
    return "\n".join(out + ports + [".EndPort", ".End", ""])


if __name__ == "__main__":
    import sys
    from boards import ALL

    print(to_spd(ALL[sys.argv[1]]()))
