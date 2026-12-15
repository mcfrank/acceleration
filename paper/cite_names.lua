-- PNAS uses numbered citations, so a narrative citation such as "Following @feng2024"
-- would print as "Following (12)". This puts the names back at render time:
-- "Following Feng et al. (12)". The .qmd text is not changed.
local names = {}

local function label(authors)
  local a = {}
  for i, x in ipairs(authors) do
    local p = x["non-dropping-particle"]
    local f = x.family or x.literal
    if f then a[#a + 1] = (p and (p .. " ") or "") .. f end
  end
  if #a == 0 then return nil end
  if #a == 1 then return a[1] end
  if #a == 2 then return a[1] .. " and " .. a[2] end
  return a[1] .. " et al."
end

local function add_names(el)
  local c = el.citations[1]
  if c.mode ~= "AuthorInText" or not names[c.id] then return nil end
  c.mode = "NormalCitation"
  el.citations[1] = c
  return { pandoc.Str(names[c.id] .. "\u{a0}"), el }
end

function Pandoc(doc)
  for _, r in ipairs(pandoc.utils.references(doc)) do
    if r.author then names[r.id] = label(r.author) end
  end
  return doc:walk { Cite = add_names }
end
