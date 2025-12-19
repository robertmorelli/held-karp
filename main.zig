const std = @import("std");
const btn = @import("builtin");

const MAX_N = 30;
const VecLen = 32;
const INF_WEIGHT: i32 = std.math.maxInt(i16);
const Vec32 = @Vector(VecLen, i32);

var input_buffer: [1048576]u8 = undefined;
var dist_buffer: [MAX_N * MAX_N]i16 = undefined;
var k_scratch: [VecLen]u32 = undefined;

fn get_input() []u8 {
    var tio = std.Io.Threaded.init(std.heap.page_allocator);
    defer tio.deinit();
    const io = tio.io();
    const stdin = std.Io.File.stdin();
    var fr = std.Io.File.reader(stdin, io, &input_buffer);
    var reader = &fr.interface;
    const len = fr.getSize() catch unreachable;
    return reader.readAlloc(std.heap.page_allocator, len) catch unreachable;
}

fn read_matrix(it: *std.mem.TokenIterator(u8, .any), n: u32) []i16 {
    const INF_EDGE: i16 = @divTrunc(std.math.maxInt(i16), @as(i16, @intCast(n)));
    const dist = dist_buffer[0 .. n * n];

    for (0..n) |i| {
        for (0..n) |j| {
            const x: i16 = std.fmt.parseInt(i16, it.next().?, 10) catch unreachable;
            if (i == j) {
                dist[n * j + i] = INF_EDGE;
            } else {
                dist[n * j + i] = x;
            }
        }
    }
    return dist;
}

// Scalar version - fastest for n <= 25
fn held_karp_scalar(n: u32, dist: []const i16) i32 {
    const pg_alloc = std.heap.page_allocator;

    const g_size: usize = (@as(usize, 1) << @intCast(n)) * n;
    const G = pg_alloc.alloc(i16, g_size) catch unreachable;
    defer pg_alloc.free(G);
    @memset(G, 0);

    const G_ptr = G.ptr;
    const dist_ptr = dist.ptr;

    // Precompute dist row pointers
    var dist_rows: [MAX_N][*]const i16 = undefined;
    for (0..n) |k| {
        dist_rows[k] = dist_ptr + k * n;
    }

    for (1..n) |k| {
        G_ptr[(@as(usize, 1) << @intCast(k)) * n + k] = dist_rows[k][0];
    }

    for (2..n) |s| {
        var S: u32 = ((@as(u32, 1) << @intCast(s)) - 1) << 1;

        while ((31 - @clz(S)) < n) {
            var tmp = S;
            var idx: u32 = 0;
            while (tmp != 0) {
                k_scratch[idx] = @ctz(tmp);
                idx += 1;
                tmp &= tmp - 1;
            }

            const G_S: [*]i16 = G_ptr + @as(usize, S) * n;

            for (0..s) |i| {
                const k = k_scratch[i];
                const s_no_k: usize = S & ~(@as(u32, 1) << @intCast(k));
                const G_s_no_k: [*]const i16 = G_ptr + s_no_k * n;
                const dist_k: [*]const i16 = dist_rows[k];
                var best: i32 = INF_WEIGHT;

                for (0..s) |j| {
                    const m = k_scratch[j];
                    const cur: i32 = @as(i32, G_s_no_k[m]) + @as(i32, dist_k[m]);
                    best = @min(best, cur);
                }
                G_S[k] = @intCast(best);
            }

            const u = S & (0 -% S);
            const v = u +% S;
            S = v +% (((v ^ S) >> @intCast(@ctz(u))) >> 2);
        }
    }

    const full: usize = ((@as(usize, 1) << @intCast(n - 1)) - 1) << 1;
    const G_full: [*]const i16 = G_ptr + full * n;
    var best: i32 = INF_WEIGHT;
    for (1..n) |k| {
        const cur: i32 = @as(i32, G_full[k]) + @as(i32, dist_rows[0][k]);
        best = @min(best, cur);
    }

    return best;
}

// Vector version - may be faster for very large n (> 25)
fn held_karp_vector(n: u32, dist: []const i16) i32 {
    const pg_alloc = std.heap.page_allocator;

    const g_size: usize = (@as(usize, 1) << @intCast(n)) * n;
    const G = pg_alloc.alloc(i16, g_size) catch unreachable;
    defer pg_alloc.free(G);
    @memset(G, 0);

    var g_arr: [VecLen]i32 = @splat(INF_WEIGHT);
    var d_arr: [VecLen]i32 = @splat(0);

    @memset(&k_scratch, 0);

    for (1..n) |k| {
        G[(@as(usize, 1) << @intCast(k)) * n + k] = dist[n * k];
    }

    for (2..n) |s| {
        var S: u32 = ((@as(u32, 1) << @intCast(s)) - 1) << 1;

        while ((31 - @clz(S)) < n) {
            var tmp = S;
            var idx: u32 = 0;
            while (tmp != 0) {
                k_scratch[idx] = @ctz(tmp);
                idx += 1;
                tmp &= tmp - 1;
            }
            while (idx < VecLen) : (idx += 1) {
                k_scratch[idx] = 0;
            }

            const S_n: usize = @as(usize, S) * n;

            for (0..s) |i| {
                const k = k_scratch[i];
                const s_no_k_n: usize = @as(usize, S & ~(@as(u32, 1) << @intCast(k))) * n;
                const k_n: usize = k * n;

                for (0..s) |j| {
                    const m = k_scratch[j];
                    g_arr[j] = G[s_no_k_n + m];
                    d_arr[j] = dist[k_n + m];
                }
                for (s..VecLen) |j| {
                    g_arr[j] = INF_WEIGHT;
                }

                const g_vec: Vec32 = g_arr;
                const d_vec: Vec32 = d_arr;
                const sum_vec = g_vec + d_vec;
                const best = @reduce(.Min, sum_vec);

                G[S_n + k] = @intCast(best);
            }

            const u = S & (0 -% S);
            const v = u +% S;
            S = v +% (((v ^ S) >> @intCast(@ctz(u))) >> 2);
        }
    }

    const full: usize = ((@as(usize, 1) << @intCast(n - 1)) - 1) << 1;
    var best: i32 = INF_WEIGHT;
    for (1..n) |k| {
        const cur: i32 = @as(i32, G[full * n + k]) + @as(i32, dist[k]);
        best = @min(best, cur);
    }

    return best;
}

// Main entry point - uses scalar version (fastest for current use cases)
fn held_karp(n: u32, dist: []const i16) i32 {
    return held_karp_scalar(n, dist);
}

pub fn main() void {
    const input = get_input();
    defer std.heap.page_allocator.free(input);

    var it = std.mem.tokenizeAny(u8, input, " \t\n\r");

    const n: u32 = std.fmt.parseInt(u32, it.next().?, 10) catch unreachable;
    const dist = read_matrix(&it, n);
    const result = held_karp(n, dist);

    std.debug.print("{}\n", .{result});
}

fn make_test_matrix(n: u32, values: []const i16) []i16 {
    const INF_EDGE: i16 = @divTrunc(std.math.maxInt(i16), @as(i16, @intCast(n)));
    const dist = dist_buffer[0 .. n * n];

    for (0..n) |i| {
        for (0..n) |j| {
            if (i == j) {
                dist[n * j + i] = INF_EDGE;
            } else {
                dist[n * j + i] = values[n * i + j];
            }
        }
    }
    return dist;
}

test "3-node triangle equal edges" {
    // Triangle with all edges = 10
    // Optimal tour: 0 -> 1 -> 2 -> 0 = 30
    const values = [_]i16{
        0,  10, 10,
        10, 0,  10,
        10, 10, 0,
    };
    const dist = make_test_matrix(3, &values);
    const result = held_karp(3, dist);
    try std.testing.expectEqual(@as(i32, 30), result);
}

test "4-node square" {
    // Square: 0-1-2-3 with edges 1, and diagonals 10
    // Optimal tour: 0 -> 1 -> 2 -> 3 -> 0 = 4
    const values = [_]i16{
        0,  1,  10, 1,
        1,  0,  1,  10,
        10, 1,  0,  1,
        1,  10, 1,  0,
    };
    const dist = make_test_matrix(4, &values);
    const result = held_karp(4, dist);
    try std.testing.expectEqual(@as(i32, 4), result);
}

test "4-node asymmetric" {
    // Asymmetric distances
    const values = [_]i16{
        0,  20, 42, 35,
        20, 0,  30, 34,
        42, 30, 0,  12,
        35, 34, 12, 0,
    };
    const dist = make_test_matrix(4, &values);
    const result = held_karp(4, dist);
    // Optimal: 0 -> 1 -> 3 -> 2 -> 0 = 20 + 34 + 12 + 42 = 108
    // Or: 0 -> 2 -> 3 -> 1 -> 0 = 42 + 12 + 34 + 20 = 108
    // Better: 0 -> 1 -> 2 -> 3 -> 0 = 20 + 30 + 12 + 35 = 97
    try std.testing.expectEqual(@as(i32, 97), result);
}

test "5-node case" {
    const values = [_]i16{
        0, 3, 4, 2, 7,
        3, 0, 4, 6, 3,
        4, 4, 0, 5, 8,
        2, 6, 5, 0, 6,
        7, 3, 8, 6, 0,
    };
    const dist = make_test_matrix(5, &values);
    const result = held_karp(5, dist);
    // Optimal tour should be 19: 0->3->2->1->4->0 = 2+5+4+3+7=21? Let me verify
    // 0->1->4->3->2->0 = 3+3+6+5+4 = 21
    // 0->3->4->1->2->0 = 2+6+3+4+4 = 19
    try std.testing.expectEqual(@as(i32, 19), result);
}

// ported from this java implementation:
// // import java.util.Scanner;
// //https://stackoverflow.com/questions/2229651/what-is-the-most-effective-way-to-erase-individual-bits-in-a-bitset-is-it-xor-o
// //https://stackoverflow.com/questions/7790233/how-to-clear-the-most-significant-bit
// public class Tsp {
//     public static void main(String[] args) {
//         Scanner scanner = new Scanner(System.in);
//         int n = scanner.nextInt(), S, tmp, i, j, k, b, s_no_k_n, cur, best, full, s, m, u, v;
//         short x;
//         short[] G = new short[(1 << n) * n];//dp table for held-karp. needs to be n*2^n
//         short[] dist = new short[n * n];//adjacency matrix
//         int[] k_scratch = new int[n];//used to encourage vectorization in the tight loop
//         final short INF_EDGE = (short)(Short.MAX_VALUE / n);//the sum of n edges should not overflow a short
//         final short INF_WEIGHT = Short.MAX_VALUE;//nothing is added to this so we just use straight max
//         for (i = 0; i < n; i++) {
//             for (j = 0; j < n; j++) {
//                 x = scanner.nextShort();
//                 if (i == j) dist[n * j + i] = INF_EDGE;// self edges are NEVER valid in an h-cycle. this is to avoid special cases in the tight loop
//                 else dist[n * j + i] = x;
//             }
//         }
//         //base case for dp. in this case its every shortest path ending in element 0 of length 1 which
//         //by definition is direct edges (in a complete graph)
//         for (k = 1; k < n; k++) G[(1 << k) * n + k] = dist[n * k];
//         for (s = 2; s < n; s++) {
//             S = ((1 << s) - 1) << 1;//this is s-1 bits that start not in the 1s place as a basis set
//             while ((31 - Integer.numberOfLeadingZeros(S)) < n) {
//                 //check that highest element in bitset is still valid
//                 tmp = S; i = 0;
//                 while (tmp != 0) {
//                     //remove lowest bit repeatedly to extract elements from set
//                     k_scratch[i++] = Integer.numberOfTrailingZeros(tmp);
//                     //https://softwareengineering.stackexchange.com/questions/219721/clearing-the-lowest-set-bit-of-a-number
//                     tmp &= tmp - 1;
//                 }
//                 for (i = 0; i < s; i++) {
//                     k = k_scratch[i];
//                     //not sure this helps but prob doesnt hurt
//                     s_no_k_n = (S & ~(1 << k)) * n;
//                     best = INF_WEIGHT;
//                     for (j = 0; j < s; j++) {
//                         //huge brain move: use the k scratch for m too since we are truly looking at a square
//                         m = k_scratch[j];
//                         //the path in subset S that ends with edge m->k
//                         cur = G[s_no_k_n + m] + dist[k * n + m];
//                         if (cur < best) best = cur;
//                     }
//                     //best case for a subproblem that ends in k
//                     G[S * n + k] = (short)best;
//                 }
//                 //https://programmingforinsomniacs.blogspot.com/2018/03/gospers-hack-explained.html
//                 //successor function for permutations on k elements in a bitset
//                 //some arcane wizardry honestly
//                 u = S & -S; v = u + S;
//                 S = v + (((v ^ S) / u) >> 2);
//             }
//         }
//         //we are closing the circuit so S is now all elements
//         //this part is closing the path into a cycle
//         full = ((1 << (n - 1)) - 1) << 1;
//         best = INF_WEIGHT;
//         for (k = 1; k < n; k++) {
//             cur = G[full * n + k] + dist[k];
//             if (cur < best) best = cur;
//         }
//         System.out.println(best);
//     }
// }
