"""Group order, display names and colours shared by all 84-sample figures."""
import csv

# order = how groups appear left-to-right in bar plots and in legends
ORDER = ['ALABIO', 'CIHATEUP', 'DEBUNG', 'MOJOSARI', 'PATEMON', 'PMP',
         'SEA', 'SOUTHASIA',
         'GUANGXI', 'CN_FUJIAN_LAYER', 'SHAOXING', 'TSAIYA', 'PEKIN', 'CHERRYVALLEY',
         'MALLARD', 'SPOTBILLED']
NAME = {'ALABIO': 'Alabio', 'CIHATEUP': 'Cihateup', 'DEBUNG': 'Debung', 'MOJOSARI': 'Mojosari',
        'PATEMON': 'Patemon', 'PMP': 'PMP Agrinak', 'SEA': 'Vietnam & Cambodia',
        'SOUTHASIA': 'Pakistan & Bangladesh', 'GUANGXI': 'Guangxi local breeds', 'CN_FUJIAN_LAYER': 'Fujian layers',
        'SHAOXING': 'Shaoxing', 'TSAIYA': 'Brown Tsaiya', 'PEKIN': 'Pekin',
        'CHERRYVALLEY': 'Cherry Valley', 'MALLARD': 'Mallard', 'SPOTBILLED': 'Spot-billed duck'}
REGION = {g: 'Indonesia' for g in ORDER[:6]}
REGION.update({'SEA': 'Mainland SE Asia', 'SOUTHASIA': 'South Asia',
               'GUANGXI': 'China & Taiwan', 'CN_FUJIAN_LAYER': 'China & Taiwan',
               'SHAOXING': 'China & Taiwan', 'TSAIYA': 'China & Taiwan',
               'PEKIN': 'Commercial meat', 'CHERRYVALLEY': 'Commercial meat',
               'MALLARD': 'Wild', 'SPOTBILLED': 'Wild'})
# Indonesian = warm hues; mainland = greens/ochre; China/Taiwan = blues; commercial = purples; wild = greys
COLOR = {'ALABIO': '#B2182B', 'CIHATEUP': '#E66101', 'DEBUNG': '#8C510A', 'MOJOSARI': '#F1A340',
         'PATEMON': '#D6604D', 'PMP': '#C51B7D',
         'SEA': '#1B9E77', 'SOUTHASIA': '#A6A61E',
         'GUANGXI': '#2166AC', 'CN_FUJIAN_LAYER': '#4393C3', 'SHAOXING': '#92C5DE', 'TSAIYA': '#053061',
         'PEKIN': '#762A83', 'CHERRYVALLEY': '#C2A5CF',
         'MALLARD': '#636363', 'SPOTBILLED': '#BDBDBD'}
MARKER = {'Indonesia': 'o', 'Mainland SE Asia': 's', 'South Asia': 'D', 'China & Taiwan': '^',
          'Commercial meat': 'P', 'Wild': 'X'}


def load_meta(path):
    """ID -> group label from metadata_84.csv."""
    with open(path, newline='') as h:
        return {r['ID']: r['Group Label'] for r in csv.DictReader(h)}

# Indonesian breeds get their own marker so they stay distinct in grey-scale print
BREED_MARKER = {'ALABIO': 'o', 'CIHATEUP': 's', 'DEBUNG': '^', 'MOJOSARI': 'v', 'PATEMON': 'D', 'PMP': 'P'}


def marker(g):
    return BREED_MARKER.get(g, MARKER[REGION[g]])


# PCA only: show the countries inside the combined SEA and SOUTHASIA groups as separate legend entries
SPLIT = {('SEA', 'Vietnam'): 'SEA_VN', ('SEA', 'Cambodia'): 'SEA_KH',
         ('SOUTHASIA', 'Pakistan'): 'SA_PK', ('SOUTHASIA', 'Bangladesh'): 'SA_BD'}
for k, nm, col, mk in [('SEA_VN', 'Vietnam', '#1B9E77', 's'), ('SEA_KH', 'Cambodia', '#7FD1B9', 'p'),
                       ('SA_PK', 'Pakistan', '#A6A61E', 'D'), ('SA_BD', 'Bangladesh', '#D8D86A', 'h')]:
    NAME[k] = nm; COLOR[k] = col; BREED_MARKER[k] = mk
    REGION[k] = 'Mainland SE Asia' if k.startswith('SEA') else 'South Asia'
ORDER_SPLIT = [x for g in ORDER for x in (['SEA_VN', 'SEA_KH'] if g == 'SEA' else
                                           ['SA_PK', 'SA_BD'] if g == 'SOUTHASIA' else [g])]


def load_meta_split(path):
    """ID -> group label, with SEA/SOUTHASIA split by Country (for PCA display only)."""
    with open(path, newline='') as h:
        return {r['ID']: SPLIT.get((r['Group Label'], r.get('Country', '')), r['Group Label'])
                for r in csv.DictReader(h)}
