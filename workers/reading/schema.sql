-- Only these two daily aggregates survive the scheduled cleanup.
CREATE TABLE IF NOT EXISTS daily_visits (
  day TEXT PRIMARY KEY,
  browser_days INTEGER NOT NULL,
  returning_days INTEGER NOT NULL
) WITHOUT ROWID;

CREATE TABLE IF NOT EXISTS daily_reading (
  day TEXT NOT NULL,
  page TEXT NOT NULL,
  views INTEGER NOT NULL,
  foreground INTEGER NOT NULL,
  active INTEGER NOT NULL,
  active30 INTEGER NOT NULL,
  active120 INTEGER NOT NULL,
  PRIMARY KEY (day, page)
) WITHOUT ROWID;

-- Browser-day and view IDs are independent. No visit-to-page link or event log.
CREATE TABLE IF NOT EXISTS recent_visits (
  day TEXT NOT NULL,
  id TEXT NOT NULL,
  is_returning INTEGER NOT NULL CHECK (is_returning IN (0, 1)),
  PRIMARY KEY (day, id)
) WITHOUT ROWID;

CREATE TABLE IF NOT EXISTS recent_views (
  day TEXT NOT NULL,
  id TEXT NOT NULL,
  page TEXT NOT NULL,
  foreground INTEGER NOT NULL CHECK (foreground BETWEEN 1 AND 86400),
  active INTEGER NOT NULL CHECK (active BETWEEN 0 AND foreground),
  PRIMARY KEY (day, id)
) WITHOUT ROWID;

-- Each aggregate changes in the same statement as its deduplication key.
CREATE TRIGGER IF NOT EXISTS count_visit AFTER INSERT ON recent_visits
BEGIN
  INSERT INTO daily_visits (day, browser_days, returning_days)
  VALUES (NEW.day, 1, NEW.is_returning)
  ON CONFLICT (day) DO UPDATE SET
    browser_days = browser_days + 1,
    returning_days = returning_days + NEW.is_returning;
END;

CREATE TRIGGER IF NOT EXISTS count_view AFTER INSERT ON recent_views
BEGIN
  INSERT INTO daily_reading (day, page, views, foreground, active, active30, active120)
  VALUES (NEW.day, NEW.page, 1, NEW.foreground, NEW.active, NEW.active >= 30, NEW.active >= 120)
  ON CONFLICT (day, page) DO UPDATE SET
    views = views + 1,
    foreground = foreground + NEW.foreground,
    active = active + NEW.active,
    active30 = active30 + (NEW.active >= 30),
    active120 = active120 + (NEW.active >= 120);
END;

CREATE TRIGGER IF NOT EXISTS advance_view AFTER UPDATE ON recent_views
BEGIN
  UPDATE daily_reading SET
    foreground = foreground + (NEW.foreground - OLD.foreground),
    active = active + (NEW.active - OLD.active),
    active30 = active30 + (OLD.active < 30 AND NEW.active >= 30),
    active120 = active120 + (OLD.active < 120 AND NEW.active >= 120)
  WHERE day = NEW.day AND page = NEW.page;
END;
