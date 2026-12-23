// Exercise the private LASTZ directory against a linear oracle, including ties.
// See README_LASTZ_REPEATS.md for build and sanitizer instructions.
#define noMemoryWrappers
#include <assert.h>
#include "../third_party/lastz/src/gapped_extend.c"

static void check_order(const alignorder* order, int by_end, size_t count)
{
    const galign *p = order->head, *previous = NULL;
    size_t seen = 0;
    for (u32 i = 0; i < order->len; ++i) {
        const alignblock* b = order->blocks + i;
        unspos max_end = 0;
        assert(b->count && b->count <= alignBlockSize);
        for (u32 j = 0; j < b->count; ++j) {
            assert(p != NULL);
            if (previous) {
                unspos old = by_end ? previous->end1 : previous->pos1;
                unspos cur = by_end ? p->end1 : p->pos1;
                if (old == cur) assert(previous->hspId > p->hspId);
                else assert(by_end ? old > cur : old < cur);
            }
            if (p->end1 > max_end) max_end = p->end1;
            ++seen;
            previous = p;
            p = by_end ? p->prev : p->next;
        }
        assert(b->maxEnd == max_end && b->tail == previous);
    }
    assert(!p && seen == count);
}

static void check_interval(alignorder* starts, alignorder* ends, unspos lo, unspos hi)
{
    overlap_scan scan = {starts->head, starts->blocks, 0};
    galign* p;
    for (p = starts->head; p; p = p->next)
        if (p->pos1 <= hi && p->end1 >= lo)
            assert(next_overlap(&scan, lo, hi) == p);
    assert(!next_overlap(&scan, lo, hi));
    alignio io = {0};
    io.anchor1 = lo;
    get_above_below(&io, starts, ends);
    for (p = starts->head; p && p->pos1 <= lo; p = p->next) {}
    assert(io.aboveList == p);
    for (p = ends->head; p && p->end1 >= lo; p = p->prev) {}
    assert(io.belowList == p);
}

static void check_segments(void)
{
    aliseg pieces[511] = {0};
    for (int n = 1; n <= 511; n += 2) {
        galign m = {0};
        m.firstSeg = pieces;
        m.lastSeg = pieces+n-1;
        for (int i = 0; i < n; ++i) {
            pieces[i].nextSeg = i+1 == n ? NULL : &pieces[i+1];
            pieces[i].type = i%2 ? horzSeg : diagSeg;
            pieces[i].e1 = 3*(i/2)+1;
        }
        for (int i = m.lastSeg->e1+1; i >= 0; --i) {
            aliseg* linear = pieces;
            while (linear && linear->e1 < (unspos)i) linear = linear->nextSeg;
            assert(segment_at(&m, i) == linear);
        }
        free(m.segments);
    }
}

int main(void)
{
    check_segments();
    alignorder starts = {0}, ends = {0};
    galign* a = calloc(4096, sizeof(*a));
    assert(a);
    srand(413);
    for (int round = 0; round < 5; ++round) {
        starts.head = ends.head = NULL;
        starts.len = ends.len = 0;
        check_interval(&starts, &ends, 0, 0);
        for (int i = 0; i < 4096; ++i) {
            galign* m = a+i;
            m->hspId = i;
            m->pos1 = round == 0 ? i : round == 1 ? 4096-i : round == 2 ? 3 : rand()%1000;
            m->end1 = m->pos1 + (round == 2 ? 0 : rand()%80);
            if (round == 4) m->end1 = (unspos)-1;
            index_align(&starts, m, false);
            index_align(&ends, m, true);
            if (i < 130 || i%31 == 0 || i == 4095) {
                check_order(&starts, 0, i+1);
                check_order(&ends, 1, i+1);
                check_interval(&starts, &ends, m->pos1, m->pos1);
                check_interval(&starts, &ends, m->end1, m->end1);
                check_interval(&starts, &ends, 28, 72);
            }
        }
    }
    free(starts.blocks);
    free(ends.blocks);
    free(a);
    puts("LASTZ interval directory, ties, boundary points and reuse passed");
    return 0;
}
