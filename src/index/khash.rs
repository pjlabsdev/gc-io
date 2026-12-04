//! Nachbau von klibs `khash` für `u32`-Schlüssel (Hashfunktion Identität), so wie htslib
//! die Bins eines Index ablegt. Die Reihenfolge, in der htslib Bins in TBI/CSI/BAI
//! schreibt, ist die Eimer-Reihenfolge dieser Tabelle. Nur mit demselben Verfahren
//! (Einfügen, Löschen, Umbau mit Verdrängen) entsteht ein byte-gleicher Index.

#[derive(Clone, Copy, PartialEq, Eq)]
enum Slot {
    Empty,
    Deleted,
    Used,
}

pub struct KhMap<V> {
    keys: Vec<u32>,
    vals: Vec<Option<V>>,
    flags: Vec<Slot>,
    size: usize,
    n_occupied: usize,
    upper_bound: usize,
}

const UPPER: f64 = 0.77;

impl<V> Default for KhMap<V> {
    fn default() -> Self {
        Self::new()
    }
}

impl<V> KhMap<V> {
    pub fn new() -> Self {
        KhMap {
            keys: Vec::new(),
            vals: Vec::new(),
            flags: Vec::new(),
            size: 0,
            n_occupied: 0,
            upper_bound: 0,
        }
    }

    pub fn len(&self) -> usize {
        self.size
    }

    pub fn is_empty(&self) -> bool {
        self.size == 0
    }

    fn n_buckets(&self) -> usize {
        self.flags.len()
    }

    fn resize(&mut self, new_n: usize) {
        let mut new_n = new_n.next_power_of_two();
        if new_n < 4 {
            new_n = 4;
        }
        if self.size >= (new_n as f64 * UPPER + 0.5) as usize {
            return;
        }
        let old_n = self.n_buckets();
        let mut new_flags = vec![Slot::Empty; new_n];
        if old_n < new_n {
            self.keys.resize(new_n, 0);
            self.vals.resize_with(new_n, || None);
        }
        let mask = new_n - 1;
        for j in 0..old_n {
            if self.flags[j] != Slot::Used {
                continue;
            }
            let mut key = self.keys[j];
            let mut val = self.vals[j].take();
            self.flags[j] = Slot::Deleted;
            loop {
                let mut i = key as usize & mask;
                let mut step = 0;
                while new_flags[i] != Slot::Empty {
                    step += 1;
                    i = (i + step) & mask;
                }
                new_flags[i] = Slot::Used;
                if i < old_n && self.flags[i] == Slot::Used {
                    std::mem::swap(&mut self.keys[i], &mut key);
                    std::mem::swap(&mut self.vals[i], &mut val);
                    self.flags[i] = Slot::Deleted;
                } else {
                    self.keys[i] = key;
                    self.vals[i] = val;
                    break;
                }
            }
        }
        if old_n > new_n {
            self.keys.truncate(new_n);
            self.vals.truncate(new_n);
        }
        self.flags = new_flags;
        self.n_occupied = self.size;
        self.upper_bound = (new_n as f64 * UPPER + 0.5) as usize;
    }

    /// Fügt ein (falls neu, mit `make()`) und gibt den Wert zurück.
    pub fn entry(&mut self, key: u32, make: impl FnOnce() -> V) -> &mut V {
        if self.n_occupied >= self.upper_bound {
            if self.n_buckets() > (self.size << 1) {
                self.resize(self.n_buckets() - 1);
            } else {
                self.resize(self.n_buckets() + 1);
            }
        }
        let nb = self.n_buckets();
        let mask = nb - 1;
        let mut x = nb;
        let mut site = nb;
        let mut i = key as usize & mask;
        if self.flags[i] == Slot::Empty {
            x = i;
        } else {
            let last = i;
            let mut step = 0;
            while self.flags[i] != Slot::Empty
                && (self.flags[i] == Slot::Deleted || self.keys[i] != key)
            {
                if self.flags[i] == Slot::Deleted {
                    site = i;
                }
                step += 1;
                i = (i + step) & mask;
                if i == last {
                    x = site;
                    break;
                }
            }
            if x == nb {
                if self.flags[i] == Slot::Empty && site != nb {
                    x = site;
                } else {
                    x = i;
                }
            }
        }
        match self.flags[x] {
            Slot::Empty => {
                self.keys[x] = key;
                self.vals[x] = Some(make());
                self.flags[x] = Slot::Used;
                self.size += 1;
                self.n_occupied += 1;
            }
            Slot::Deleted => {
                self.keys[x] = key;
                self.vals[x] = Some(make());
                self.flags[x] = Slot::Used;
                self.size += 1;
            }
            Slot::Used => {}
        }
        self.vals[x].as_mut().unwrap()
    }

    fn find(&self, key: u32) -> Option<usize> {
        let nb = self.n_buckets();
        if nb == 0 {
            return None;
        }
        let mask = nb - 1;
        let mut i = key as usize & mask;
        let last = i;
        let mut step = 0;
        while self.flags[i] != Slot::Empty
            && (self.flags[i] == Slot::Deleted || self.keys[i] != key)
        {
            step += 1;
            i = (i + step) & mask;
            if i == last {
                return None;
            }
        }
        if self.flags[i] == Slot::Used {
            Some(i)
        } else {
            None
        }
    }

    pub fn get(&self, key: u32) -> Option<&V> {
        self.find(key).map(|i| self.vals[i].as_ref().unwrap())
    }

    pub fn get_mut(&mut self, key: u32) -> Option<&mut V> {
        self.find(key).map(|i| self.vals[i].as_mut().unwrap())
    }

    pub fn remove(&mut self, key: u32) -> Option<V> {
        let i = self.find(key)?;
        self.flags[i] = Slot::Deleted;
        self.size -= 1;
        self.vals[i].take()
    }

    /// Schlüssel in Eimer-Reihenfolge (wie `kh_begin..kh_end`).
    pub fn keys_in_order(&self) -> Vec<u32> {
        (0..self.n_buckets())
            .filter(|&i| self.flags[i] == Slot::Used)
            .map(|i| self.keys[i])
            .collect()
    }

    /// Einträge in Eimer-Reihenfolge.
    pub fn iter(&self) -> impl Iterator<Item = (u32, &V)> {
        (0..self.n_buckets())
            .filter(move |&i| self.flags[i] == Slot::Used)
            .map(move |i| (self.keys[i], self.vals[i].as_ref().unwrap()))
    }
}
