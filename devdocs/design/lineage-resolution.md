# Resolving run lineages: findings and a proposal

*Status: research note for ethzplus/evoland.plus#179, nothing here is implemented.*

It asks whether (a) lineage metadata updated in the same transaction as the data, and (b) a schema with views and prepared statements declared when a database is first opened, would make reads through a run's lineage faster and easier to understand.

## Summary

- **Views: yes, for clarity.** They replace the `lineage` and `nearest_<table>` CTEs that the query files repeat. In `figure_of_merit.sql`, 70 lines become 11, with the same results.
- **Transactional metadata: yes, but only a slice index**, i.e. which run holds which slice. Without it, the views are slower than today's queries on large tables.
- **A stored closure of `runs_t` is not needed.** Recursion over 10 000 runs costs 3 to 14 ms more than reading a stored closure.
- **A fully resolved lookup table should not be stored.** Under concurrent writers it either goes stale silently or makes the writers conflict.
- **Prepared statements bring nothing** measurable with DuckLake.
- **Independent of all this**, replacing one `semi join` by an `inner join` in `inst/lineage_read.sql` speeds up current reads.

## What the issues say

| Issue | Relevance |
| --- | --- |
| #179 (open) | Collects the options: views, a session-side copy, tables maintained in the catalog |
| #106 (closed) | Proposed the closure table and an append-only `runs_t`; caching was done in #173, the rest moved to #179 |
| #108 (closed) | Proposed the slice index, to be measured first; folded into #179 |
| #107 (closed) | Measured that concurrent inserts commit while updates and deletes conflict; led to one transaction per commit (#167) |
| #105 (closed) | Declared each table's schema and its `inherit_by` as data (#153), the precondition for generating views |
| #93, #97, #98, #99, #209 (closed) | Bugs from code deciding for itself which run's rows apply |
| #177, #201 (merged) | Today's CTE pattern, and restricting its slice lookup to the lineage's files |
| #85 (closed) | Fixed cost per catalog query, which dominates on small domains |
| #58, #180 (open) | May add run-scoped tables or slices; each would need another `nearest_<table>` CTE today |
| #130 (open) | Has to explain slice inheritance to users; a view gives something to point at |
| #211 (open) | Also concerns what happens when a database is opened |

## Reads

4.1 M cells, 81 runs, 426 M rows of land use in 104 files, SQLite catalog, 4 cores, warm; milliseconds.
"Today" is `$get_read_expr(table, id_run)` with a filter around it.

| Approach | 20 rows of `trans_demand_t` | One period of land use | One predictor | All periods | One period of 40 runs |
| --- | --- | --- | --- | --- | --- |
| Today | 58 | 312 | 577 | 859 | 1745 (hand-written CTEs) |
| Today, with `inner join` | 54 | 141 | 150 | 1030 | |
| View, slices scanned from the data | 56 | 563 | 117 | | |
| Macro taking `id_run` | 53 | 151 | 179 | 826 | 3640 |
| **View on a slice index** | 59 | 108 | 93 | 225 | 1249 |
| View on a slice index and a stored closure | 52 | 99 | 81 | 415 | 2314 |
| Stored, fully resolved table | 48 | 69 | 79 | 293 | 2160 |
| Resolved temporary table per session | 34 | 54 | 65 | 368 | 1655 |

Medians of three runs; "all periods" is one run after a warm-up, "40 runs" the faster of two.
Differences below about 30 % are within the noise.

- **The slice index is what makes views fast.** DuckDB does not pass the filter on the reading run on to the slice scan, so the plain view reads every file that holds the period (19 instead of 1). This answers the first option's open question in #179, and it gets worse with the number of runs.
- **Small tables gain nothing.** Their time is planning (about 20 ms) and 7 to 13 catalog queries.
- **PostgreSQL and DuckDB-file catalogs behave the same.** On a small lake, the view on a slice index took 60 ms (SQLite), 46 ms (DuckDB) and 41 ms (PostgreSQL on the same machine). The number of catalog queries is similar, so a remote catalog adds its latency for each.
- **Overall effect.** `allocate()` for one period on the 900-cell test fixture takes about 2.3 s, of which about 0.8 s are 14 reads through a lineage. No design here changes this by more than a few tenths of a second.

### The semi join in `lineage_read.sql`

The final `semi join nearest` makes DuckDB read files of runs outside the lineage.
`nearest` holds each slice once, so an `inner join` returns the same rows.

- Usual gain when a filter is applied: about 1.6 to 3.8 times (anterior map in `allocation_context()` 426 to 265 ms, `$fetch()` of one period 921 to 339 ms). Reads of all periods and of small tables gain nothing.
- Worst case: with a stored range of period ids up to 40, as with yearly periods, DuckDB chose a plan that took 2 to 4 s instead of 0.15 s. It did not at a range of 20, nor at a range of 99 on a table of 22 M rows.
- With the change in `lineage_read.sql` and `trans_read.sql`, seven test files pass (493 results): `test_integ_allocation`, `test_integ_trans_models_t`, `test_integ_trans_preds_t`, `test_db_evoland`, `test_db_ducklake`, `test_validation`, `test_pred_data_t`. The full suite was not run.
- `lulc_area.sql` and `trans_rates.sql` resolve several runs at once, so their `nearest_lulc` can repeat a slice. There the `semi join` must stay, or join a `distinct`.

## Transactional metadata

Tested with two connections that commit overlapping transactions.

| Stored metadata | Run 2 registered under run 1 while run 1 gains a slice | Two runs written at once |
| --- | --- | --- |
| Fully resolved, insert-only | Both commit, and **run 2 reads the wrong ancestor from then on** | |
| Fully resolved, replacing rows | The second commit fails and has to be repeated | Conflict |
| Slice index, `merge` | | Conflict |
| **Slice index, insert if missing** | Correct | Both commit |

The rule behind this: a stored row may only state a fact about its own run.
"Run 1 holds period 5" is such a fact; "run 2 reads period 5 from run 1" depends on other runs, and snapshot isolation does not protect it.

- **Cost:** 15 ms per commit on SQLite, 8 ms on PostgreSQL.
- **Main risk:** a write that bypasses `$commit()` leaves the index stale, and the slice is then ignored without an error. DuckLake has no triggers or constraints to prevent it. It needs a check that compares the index with the data (1.8 s for the 426 M rows).
- **Deletes:** `$delete_from()` and overwriting commits would have to remove index rows of slices that are gone. Otherwise the run reads an empty slice instead of its ancestor's. Such a delete conflicts with concurrent inserts and is retried by `$transaction()`.
- **DuckLake's own file statistics** give the same slices in 18 ms, without an index. They miss small writes that DuckLake keeps in the catalog instead of a file, so they are not a safe source on their own.

## Declaring the schema on first opening

Creating the 14 tables and 10 views took 133 ms in one snapshot, and did not slow down later opening, reads or commits.

What it gives:

- Views for every tool. They work under any name the catalog is attached as, and read-only.
- No special cases for missing tables, such as `own_rows_read_expr()`. Today, `allocate()` with the greedy allocator fails if `alloc_params_t` was never written, although that allocator does not read it.

What to know:

- `table_spec()` needs real SQL types: `list` stands for integer lists, structs and blobs today.
- `$list_tables()` would list the views too.
- Views with `*` follow added columns and overwritten tables.
- Views cannot be read with `at (version => ...)`; tables can.
- **Macros should not be stored in the catalog.** Their table names resolve only under the name the catalog was attached as when they were created.
- **Prepared statements** took 46 to 51 ms against 55 ms for the plain statement on the small table, and 83 to 85 against 83 ms on land use, with the same 13 catalog queries.

## Proposal

```sql
-- facts about single runs, inserted in the transaction that writes the data
create table lulc_data_slices_t (id_run integer, id_period integer);

create view runs_lineage_v as
with recursive lineage as (
  select id_run as id_run_origin, id_run, parent_id_run, 0 as depth from runs_t
  union all
  select l.id_run_origin, r.id_run, r.parent_id_run, l.depth + 1
  from runs_t r inner join lineage l on r.id_run = l.parent_id_run
)
select id_run_origin, id_run, depth from lineage;

-- generated from table_spec(): the key columns of a slice are its inherit_by
create view lulc_data_resolved_v as
select n.id_run_origin, t.*
from lulc_data_t t
inner join (
  select l.id_run_origin, s.id_period, arg_min(s.id_run, l.depth) as id_run
  from runs_lineage_v l inner join lulc_data_slices_t s using (id_run)
  group by all
) n using (id_run, id_period);

-- every read
from lulc_data_resolved_v where id_run_origin = 3 and id_period = 4;
```

Steps, each useful without the next:

1. `inner join` in `lineage_read.sql` and `trans_read.sql`.
2. Declare tables on first opening, with SQL types in `table_spec()`.
3. Slice index for `lulc_data_t`, `pred_data_t` and `trans_pot_t`, maintained in `$commit()` and `$delete_from()`, with a check and a one-off fill for existing databases. The other run-scoped tables are small enough to scan.
4. Generate the views, then move the query files over one at a time, comparing results.

## Limits

- Synthetic data; one machine; PostgreSQL only locally; data files only on a local disk, not S3.
- The large reads used session views with the same definition as catalog views; catalog views were tested on small databases.
- Tested with DuckDB 2.0.1 by experiment. The DuckLake documentation was not reachable from the test environment.
- `pred_wide.sql` was not rewritten. It falls back to period 0, which a view per table does not cover.
