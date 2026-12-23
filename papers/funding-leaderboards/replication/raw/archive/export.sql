BEGIN ISOLATION LEVEL REPEATABLE READ READ ONLY;
SET LOCAL statement_timeout='90s';
SET LOCAL lock_timeout='2s';
COPY (select m.provider,m.underlying,m.id,m.category,m.identity_verified,m.unit_factor,
(extract(epoch from f.settled_at)*1000)::bigint, f.rate
from funding_events f join markets m on m.id=f.market_id
where m.quote='USDT' and m.product='perp' and m.provider in ('binance','mexc','bybit','aster','kucoin','gate','bitget','okx','bingx','htx')
and not coalesce(m.metadata->>'payoff'='inverse' or m.metadata#>>'{native,ctType}'='inverse' or m.metadata#>>'{native,isInverse}'='true',false)
and f.settled_at >= '2025-11-14 00:00+00' and f.settled_at < '2026-12-22 00:05+00') TO STDOUT WITH CSV;
ROLLBACK;
