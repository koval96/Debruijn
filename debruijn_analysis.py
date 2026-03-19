from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Set, Tuple
import argparse
import json
from Bio import SeqIO


def read_sequences(path: Path) -> Iterator[str]:
    """
    Универсальный ридер для FASTA/FASTQ.
    Возвращает только нуклеотидные последовательности (в верхнем регистре).
    """
    suffix = path.suffix.lower()

    if suffix in {".fa", ".fna", ".fasta"}:
        yield from read_fasta(path)
    elif suffix in {".fq", ".fastq"}:
        yield from read_fastq(path)
    else:
        raise ValueError(f"Неподдерживаемый формат файла: {path}")


def read_fasta(path: Path) -> Iterator[str]:
    """
    Чтение FASTA через Biopython SeqIO.
    """
    for record in SeqIO.parse(str(path), "fasta"):
        yield str(record.seq).upper()


def read_fastq(path: Path) -> Iterator[str]:
    """
    Чтение FASTQ через Biopython SeqIO.
    """
    for record in SeqIO.parse(str(path), "fastq"):
        yield str(record.seq).upper()


def is_dna_acgt(seq: str) -> bool:
    """
    Проверка, что последовательность состоит только из A/C/G/T.
    """
    return not (set(seq) - {"A", "C", "G", "T"})


def prepare_sequences_for_k(sequences: Iterable[str], k: int) -> Tuple[List[str], Dict[str, int]]:
    """
    Подготовка (фильтрация) последовательностей для конкретного k.

    Оставляем только последовательности:
    - длиной >= k+1,
    - содержащие только A/C/G/T.
    """
    kept: List[str] = []
    total = 0
    dropped_short = 0
    dropped_non_acgt = 0

    for seq in sequences:
        total += 1
        s = seq.upper()

        if len(s) < k + 1:
            dropped_short += 1
            continue

        if not is_dna_acgt(s):
            dropped_non_acgt += 1
            continue

        kept.append(s)

    stats = {
        "total": total,
        "kept": len(kept),
        "dropped_short": dropped_short,
        "dropped_non_acgt": dropped_non_acgt,
    }
    return kept, stats


def write_sequences_fasta(sequences: Iterable[str], output_path: Path, header_prefix: str) -> int:
    """
    Сохранение набора последовательностей в FASTA.
    Используется для сохранения отфильтрованных прочтений.
    """
    written = 0
    with output_path.open("w", encoding="utf-8") as out:
        for i, seq in enumerate(sequences, start=1):
            written += 1
            out.write(f">{header_prefix}_{i}\n")
            for j in range(0, len(seq), 80):
                out.write(seq[j : j + 80] + "\n")
    return written

@dataclass
class EdgeData:
    sequence: str
    coverage: float
    kplus1_len: int


class DeBruijnGraph:
    def __init__(self, k: int) -> None:
        if k < 1:
            raise ValueError("k должен быть >= 1")

        self.k = k
        self.edges: Dict[Tuple[str, str], EdgeData] = {}
        self.out_adj: Dict[str, Set[str]] = {}
        self.in_adj: Dict[str, Set[str]] = {}

    def _ensure_node(self, node: str) -> None:
        if node not in self.out_adj:
            self.out_adj[node] = set()
        if node not in self.in_adj:
            self.in_adj[node] = set()

    def _add_edge(self, u: str, v: str, edge_seq: str, coverage_inc: float = 1.0, kplus1_len: int = 1) -> None:
        self._ensure_node(u)
        self._ensure_node(v)

        key = (u, v)
        if key in self.edges:
            self.edges[key].coverage += coverage_inc
        else:
            self.edges[key] = EdgeData(sequence=edge_seq, coverage=coverage_inc, kplus1_len=kplus1_len)
            self.out_adj[u].add(v)
            self.in_adj[v].add(u)

    def add_sequence(self, seq: str) -> None:
        """
        Добавляет в граф все (k+1)-меры из одной последовательности.
        """
        if len(seq) < self.k + 1:
            return

        for i in range(len(seq) - self.k):
            k1 = seq[i : i + self.k + 1]

            if set(k1) - {"A", "C", "G", "T"}:
                continue

            u = k1[:-1]
            v = k1[1:]
            self._add_edge(u, v, edge_seq=k1, coverage_inc=1.0, kplus1_len=1)

    def build_from_sequences(self, sequences: Iterable[str]) -> None:
        for seq in sequences:
            self.add_sequence(seq)

    def nodes_count(self) -> int:
        return len(self.out_adj)

    def edges_count(self) -> int:
        return len(self.edges)

    def in_degree(self, node: str) -> int:
        return len(self.in_adj.get(node, set()))

    def out_degree(self, node: str) -> int:
        return len(self.out_adj.get(node, set()))

    def compress(self) -> "DeBruijnGraph":
        """
        Сжатие линейных путей:
        - внутренние вершины с in=1 и out=1 удаляются;
        - на ребре хранится длинная последовательность пути;
        - coverage ребра = среднее покрытие по (k+1)-мерам пути;
        - kplus1_len ребра = число (k+1)-меров в пути.
        """
        compressed = DeBruijnGraph(self.k)

        if not self.edges:
            return compressed

        visited_edges: Set[Tuple[str, str]] = set()
        nodes = list(self.out_adj.keys())

        def is_linear(node: str) -> bool:
            return self.in_degree(node) == 1 and self.out_degree(node) == 1

        for start in nodes:
            if self.out_degree(start) == 0:
                continue
            if is_linear(start):
                continue

            for nxt in list(self.out_adj[start]):
                first_edge = (start, nxt)
                if first_edge in visited_edges:
                    continue

                path_nodes = [start, nxt]
                path_edges = [first_edge]
                visited_edges.add(first_edge)

                curr = nxt
                while is_linear(curr):
                    next2 = next(iter(self.out_adj[curr]))
                    edge2 = (curr, next2)
                    if edge2 in visited_edges:
                        break
                    path_nodes.append(next2)
                    path_edges.append(edge2)
                    visited_edges.add(edge2)
                    curr = next2

                edge_sequence = path_nodes[0]
                for node in path_nodes[1:]:
                    edge_sequence += node[-1]

                cov_values = [self.edges[e].coverage for e in path_edges]
                mean_cov = sum(cov_values) / len(cov_values)
                k1_len = len(path_edges)

                compressed._add_edge(
                    path_nodes[0],
                    path_nodes[-1],
                    edge_seq=edge_sequence,
                    coverage_inc=mean_cov,
                    kplus1_len=k1_len,
                )

        for (u, v), _ed in list(self.edges.items()):
            if (u, v) in visited_edges:
                continue

            cycle_nodes = [u, v]
            cycle_edges = [(u, v)]
            visited_edges.add((u, v))

            curr = v
            while True:
                next2 = next(iter(self.out_adj[curr]))
                edge2 = (curr, next2)
                if edge2 in visited_edges:
                    break
                cycle_nodes.append(next2)
                cycle_edges.append(edge2)
                visited_edges.add(edge2)
                curr = next2

            edge_sequence = cycle_nodes[0]
            for node in cycle_nodes[1:]:
                edge_sequence += node[-1]

            cov_values = [self.edges[e].coverage for e in cycle_edges]
            mean_cov = sum(cov_values) / len(cov_values)
            k1_len = len(cycle_edges)

            compressed._add_edge(
                cycle_nodes[0],
                cycle_nodes[-1],
                edge_seq=edge_sequence,
                coverage_inc=mean_cov,
                kplus1_len=k1_len,
            )

        return compressed

    def remove_edge(self, u: str, v: str) -> None:
        key = (u, v)
        if key not in self.edges:
            return

        del self.edges[key]
        self.out_adj[u].discard(v)
        self.in_adj[v].discard(u)

    def remove_low_coverage_edges(self, min_coverage: float) -> int:
        """
        Удаляем ребра с покрытием ниже порога.
        Возвращаем число удаленных ребер.
        """
        to_remove = [(u, v) for (u, v), ed in self.edges.items() if ed.coverage < min_coverage]
        for u, v in to_remove:
            self.remove_edge(u, v)
        return len(to_remove)

    def remove_short_tips(self, max_tip_k1_len: int) -> int:
        """
        Удаляем короткие тупиковые ветви (tips) в сжатом графе:
        - ребро считается tip, если его конец имеет out-degree = 0 и in-degree = 1,
          а длина ребра <= max_tip_k1_len;
        - аналогично для входного тупика (in-degree = 0, out-degree = 1).

        Возвращаем число удаленных ребер.
        """
        to_remove: Set[Tuple[str, str]] = set()

        for (u, v), ed in self.edges.items():
            # Выходной тупик
            if self.out_degree(v) == 0 and self.in_degree(v) == 1 and ed.kplus1_len <= max_tip_k1_len:
                to_remove.add((u, v))

            # Входной тупик
            if self.in_degree(u) == 0 and self.out_degree(u) == 1 and ed.kplus1_len <= max_tip_k1_len:
                to_remove.add((u, v))

        for u, v in to_remove:
            self.remove_edge(u, v)

        return len(to_remove)

    def write_contigs_fasta(self, output_path: Path, min_len: int = 1) -> int:
        """
        Сохраняем последовательности ребер сжатого графа как контиги в FASTA.
        Возвращаем число записанных контигов.
        """
        written = 0

        with output_path.open("w", encoding="utf-8") as out:
            for idx, ((u, v), ed) in enumerate(sorted(self.edges.items()), start=1):
                seq = ed.sequence
                if len(seq) < min_len:
                    continue

                written += 1
                header = (
                    f">contig_{idx} "
                    f"from={u} to={v} "
                    f"len={len(seq)} "
                    f"k1_len={ed.kplus1_len} "
                    f"cov={ed.coverage:.3f}"
                )
                out.write(header + "\n")

                for i in range(0, len(seq), 80):
                    out.write(seq[i : i + 80] + "\n")

        return written

    def write_gfa(self, output_path: Path) -> None:
        """
        Экспорт графа в GFA1:
        - S-строки: сегменты (ребра сжатого графа);
        - L-строки: связи между сегментами, если конец первого совпадает с началом второго.
        """
        edge_to_seg: Dict[Tuple[str, str], str] = {}
        sorted_edges = sorted(self.edges.items())

        for i, ((u, v), _ed) in enumerate(sorted_edges, start=1):
            edge_to_seg[(u, v)] = f"s{i}"

        with output_path.open("w", encoding="utf-8") as out:
            out.write("H\tVN:Z:1.0\n")

            for (u, v), ed in sorted_edges:
                seg_id = edge_to_seg[(u, v)]
                out.write(
                    f"S\t{seg_id}\t{ed.sequence}\tLN:i:{len(ed.sequence)}\tDP:f:{ed.coverage:.3f}\tKC:i:{ed.kplus1_len}\n"
                )

            for (u1, v1), _ed1 in sorted_edges:
                seg1 = edge_to_seg[(u1, v1)]
                for v2 in sorted(self.out_adj.get(v1, set())):
                    e2 = (v1, v2)
                    if e2 not in self.edges:
                        continue
                    seg2 = edge_to_seg[e2]
                    overlap = max(self.k - 1, 0)
                    out.write(f"L\t{seg1}\t+\t{seg2}\t+\t{overlap}M\n")


def summarize_graph(g: DeBruijnGraph) -> Dict[str, float]:
    covs = [ed.coverage for ed in g.edges.values()]
    lens = [ed.kplus1_len for ed in g.edges.values()]
    seq_lens = [len(ed.sequence) for ed in g.edges.values()]

    if covs:
        cov_min = min(covs)
        cov_mean = sum(covs) / len(covs)
        cov_max = max(covs)
    else:
        cov_min = cov_mean = cov_max = 0.0

    if lens:
        k1_min = min(lens)
        k1_mean = sum(lens) / len(lens)
        k1_max = max(lens)
    else:
        k1_min = k1_mean = k1_max = 0.0

    if seq_lens:
        contig_min = min(seq_lens)
        contig_mean = sum(seq_lens) / len(seq_lens)
        contig_max = max(seq_lens)
    else:
        contig_min = contig_mean = contig_max = 0.0

    return {
        "nodes": g.nodes_count(),
        "edges": g.edges_count(),
        "coverage_min": cov_min,
        "coverage_mean": cov_mean,
        "coverage_max": cov_max,
        "k1_len_min": k1_min,
        "k1_len_mean": k1_mean,
        "k1_len_max": k1_max,
        "contig_min": contig_min,
        "contig_mean": contig_mean,
        "contig_max": contig_max,
    }


def run_pipeline(
    input_path: Path,
    out_dir: Path,
    k_values: List[int],
    apply_cleaning: bool,
    min_coverage: float,
    tip_len: int,
    contig_min_len: int,
    save_filtered_reads: bool,
) -> Dict[str, Dict[str, Dict[str, float]]]:
    """
    Запускаем полный пайплайн:
    1) обычный граф,
    2) сжатие,
    3) (опционально) очистка + повторное сжатие,
    4) экспорт FASTA/GFA + сбор метрик.
    """
    out_dir.mkdir(parents=True, exist_ok=True)

    source_sequences = list(read_sequences(input_path))
    report: Dict[str, Dict[str, Dict[str, float]]] = {}

    for k in k_values:
        k_tag = f"k{k}"
        k_dir = out_dir / k_tag
        k_dir.mkdir(parents=True, exist_ok=True)

        sequences, prep_stats = prepare_sequences_for_k(source_sequences, k)

        if save_filtered_reads:
            write_sequences_fasta(sequences, k_dir / "filtered_reads.fasta", header_prefix=f"k{k}_read")

        g = DeBruijnGraph(k)
        g.build_from_sequences(sequences)

        gc = g.compress()

        pre_gfa = k_dir / "graph_pre_clean.gfa"
        pre_fasta = k_dir / "contigs_pre_clean.fasta"
        gc.write_gfa(pre_gfa)
        contigs_pre = gc.write_contigs_fasta(pre_fasta, min_len=contig_min_len)

        section: Dict[str, Dict[str, float]] = {
            "raw": summarize_graph(g),
            "compressed_pre_clean": summarize_graph(gc),
            "input_filtering": {k1: float(v) for k1, v in prep_stats.items()},
        }
        section["compressed_pre_clean"]["contigs_written"] = float(contigs_pre)

        if apply_cleaning:
            removed_tips = gc.remove_short_tips(max_tip_k1_len=tip_len)
            removed_low_cov = gc.remove_low_coverage_edges(min_coverage=min_coverage)
            gc2 = gc.compress()

            post_gfa = k_dir / "graph_post_clean.gfa"
            post_fasta = k_dir / "contigs_post_clean.fasta"
            gc2.write_gfa(post_gfa)
            contigs_post = gc2.write_contigs_fasta(post_fasta, min_len=contig_min_len)

            section["cleaning"] = {
                "removed_tips": float(removed_tips),
                "removed_low_cov_edges": float(removed_low_cov),
            }
            section["compressed_post_clean"] = summarize_graph(gc2)
            section["compressed_post_clean"]["contigs_written"] = float(contigs_post)

        report[k_tag] = section

    return report


def save_report_json(report: Dict[str, Dict[str, Dict[str, float]]], output_path: Path) -> None:
    with output_path.open("w", encoding="utf-8") as out:
        json.dump(report, out, ensure_ascii=False, indent=2)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Построение/очистка/экспорт графа де Брейна и сжатого графа"
    )
    parser.add_argument("--input", required=True, help="Путь к входному FASTA/FASTQ")
    parser.add_argument("--out-dir", required=True, help="Папка для результатов")
    parser.add_argument("--k", nargs="+", required=True, type=int, help="Список значений k")

    parser.add_argument(
        "--clean",
        action="store_true",
        help="Применять очистку (tips + low coverage), затем повторно сжимать",
    )
    parser.add_argument("--min-coverage", type=float, default=2.0, help="Порог min coverage для удаления ребер")
    parser.add_argument("--tip-len", type=int, default=3, help="Макс. длина tip (в (k+1)-мерах)")
    parser.add_argument("--contig-min-len", type=int, default=1, help="Мин. длина контига для FASTA")
    parser.add_argument(
        "--save-filtered-reads",
        action="store_true",
        help="Сохранять отфильтрованные последовательности (для каждого k) в filtered_reads.fasta",
    )

    args = parser.parse_args()

    input_path = Path(args.input)
    out_dir = Path(args.out_dir)

    report = run_pipeline(
        input_path=input_path,
        out_dir=out_dir,
        k_values=args.k,
        apply_cleaning=args.clean,
        min_coverage=args.min_coverage,
        tip_len=args.tip_len,
        contig_min_len=args.contig_min_len,
        save_filtered_reads=args.save_filtered_reads,
    )

    save_report_json(report, out_dir / "summary.json")

    print("Готово.")
    print(f"Вход: {input_path}")
    print(f"Результаты: {out_dir}")
    print(f"k: {args.k}")
    if args.clean:
        print(f"Очистка: min_coverage={args.min_coverage}, tip_len={args.tip_len}")


if __name__ == "__main__":
    main()
