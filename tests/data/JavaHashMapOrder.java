// Writes crates/core/src/java/hash_map_order.tsv: the iteration order of a
// java.util.HashMap after a sequence of put and remove calls, and of a
// HashSet<Integer> copied from a list then given one add. crates/core/src/java.rs
// (StringHashMapOrder, IntHashMapOrder, integer_hash_set_order) must give the same
// orders (java::hash_map::tests::jvm_table). Run once with the JVM the `picard`
// wrapper uses, under the Picard queue lock:
//   .venv/bin/python -c "import sys; sys.path.insert(0, 'tests/concordance'); import picard_lock, subprocess
//   with picard_lock.held():
//       subprocess.run(['/opt/homebrew/opt/openjdk/bin/java', 'tests/data/JavaHashMapOrder.java'],
//                      stdout=open('crates/core/src/java/hash_map_order.tsv', 'w'), check=True)"
//
// Lines, tab separated:
//   S <case> put <key> | S <case> remove <key> | S <case> order <keys, space separated>
//   M <case> put <int> | M <case> remove <int> | M <case> order <ints, space separated>
//   I <case> from <ints, comma separated> add <int> order <ints, space separated>
// S cases use HashMap<String, Integer>, M cases HashMap<Integer, Integer>, I cases
// new HashSet<Integer>(list) then add, as CoordinateSortedPairInfoMap's iterator builds
// its set of reference indices.
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;

public class JavaHashMapOrder {
    static final StringBuilder OUT = new StringBuilder();

    static final class Strings {
        final String name;
        final Map<String, Integer> map = new HashMap<>();
        Strings(String name) { this.name = name; }
        void put(String key) {
            map.put(key, 0);
            OUT.append("S\t").append(name).append("\tput\t").append(key).append('\n');
        }
        void remove(String key) {
            map.remove(key);
            OUT.append("S\t").append(name).append("\tremove\t").append(key).append('\n');
        }
        void order() {
            OUT.append("S\t").append(name).append("\torder\t").append(String.join(" ", map.keySet())).append('\n');
        }
    }

    static final class Ints {
        final String name;
        final Map<Integer, Integer> map = new HashMap<>();
        Ints(String name) { this.name = name; }
        void put(int key) {
            map.put(key, 0);
            OUT.append("M\t").append(name).append("\tput\t").append(key).append('\n');
        }
        void remove(int key) {
            map.remove(key);
            OUT.append("M\t").append(name).append("\tremove\t").append(key).append('\n');
        }
        void order() {
            List<String> keys = new ArrayList<>();
            for (Integer k : map.keySet()) keys.add(k.toString());
            OUT.append("M\t").append(name).append("\torder\t").append(String.join(" ", keys)).append('\n');
        }
    }

    static void set(String name, List<Integer> from, int add) {
        HashSet<Integer> set = new HashSet<>(from);
        set.add(add);
        List<String> f = new ArrayList<>();
        for (Integer v : from) f.add(v.toString());
        List<String> o = new ArrayList<>();
        for (Integer v : set) o.add(v.toString());
        OUT.append("I\t").append(name).append("\tfrom\t").append(String.join(",", f))
                .append("\tadd\t").append(add).append("\torder\t").append(String.join(" ", o)).append('\n');
    }

    static List<Integer> range(int from, int to) {
        List<Integer> out = new ArrayList<>();
        for (int i = from; i < to; i++) out.add(i);
        return out;
    }

    public static void main(String[] args) {
        // The names of the probe mate_not_found_order, in record order.
        Strings a = new Strings("mate_not_found_order");
        for (String k : new String[] {"zeta", "alpha", "r1", "r10", "r2", "Aa", "BB", "read:1:2"}) a.put(k);
        a.order();

        // The names of the probe matenotfound.
        Strings b = new Strings("matenotfound");
        for (String k : new String[] {"palpha", "pb", "pzz9", "pq", "pread:1:2", "pA", "pAa", "pBB"}) b.put(k);
        b.order();

        // The 99 pending names of x_max_output_with_mates.
        Strings c = new Strings("x_max_output_with_mates");
        for (int i = 0; i < 99; i++) c.put("m" + i);
        c.order();

        // The names of mnf_refs.
        Strings d = new Strings("mnf_refs");
        for (String k : new String[] {"ak1", "ak2", "ak3", "bk1", "bk2", "ck1", "ck2", "ck3"}) d.put(k);
        d.order();

        // 200 names with removals and names put again after their removal.
        Strings e = new Strings("removals_200");
        for (int i = 0; i < 200; i++) {
            e.put("n" + i);
            if (i % 3 == 2) e.remove("n" + (i - 1));
            if (i % 50 == 49) e.put("n" + (i - 48));
        }
        for (int i = 0; i < 200; i += 7) e.remove("n" + i);
        for (int i = 0; i < 40; i += 4) e.put("n" + i);
        e.order();

        // A resize after removals: 12 names fill 16 slots, 6 go, 20 more come.
        Strings f = new Strings("resize_after_removals");
        for (int i = 0; i < 12; i++) f.put("a" + i);
        for (int i = 0; i < 6; i++) f.remove("a" + i);
        for (int i = 0; i < 20; i++) f.put("b" + i);
        f.order();

        // Nine names of one hash code after three others, "x1" in their bucket of 16
        // slots: a put into a bin of 8 calls treeifyBin, which doubles a table under 64
        // slots, so the eighth makes 32 slots and the ninth 64, no tree. Twelve names
        // after them keep the size at 24, the threshold of 32 slots.
        Strings g = new Strings("bin_of_8_under_64");
        String[] same = {"AaAaAaAa", "AaAaAaBB", "AaAaBBAa", "AaAaBBBB", "AaBBAaAa", "AaBBAaBB", "AaBBBBAa",
            "AaBBBBBB", "BBAaAaAa"};
        for (int i = 0; i < 3; i++) g.put("x" + i);
        for (String name : same) g.put(name);
        for (int i = 0; i < 12; i++) g.put("k" + i);
        g.order();

        // A HashMap<Integer, Integer>, as CoordinateSortedPairInfoMap.sizeOfMapOnDisk.
        Ints h = new Ints("size_of_map_on_disk");
        for (int k : new int[] {3, 1, -1, 0, 2, 16, 17, 33}) h.put(k);
        h.remove(1);
        h.put(1);
        h.put(3);
        h.remove(-1);
        h.put(-1);
        h.order();

        // The reference index sets of the iterator.
        set("zero_minus_one_then_one", List.of(0, -1), 1);
        set("two_then_minus_one", List.of(2), -1);
        set("zero_to_19_then_20", range(0, 20), 20);
        set("minus_one_zero_then_minus_one", List.of(-1, 0), -1);
        set("twelve", range(-1, 11), 11);
        set("twenty_four", range(-1, 23), 23);
        set("forty_eight", range(-1, 47), 47);
        set("wide", List.of(65536, 1, 65537, -1, 131072, 0), 16);

        System.out.print(OUT);
    }
}
