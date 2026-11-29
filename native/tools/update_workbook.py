#!/usr/bin/env python3
"""Merge committed Hurwitz records into one XLSX using Python's standard library.

Only the selected group worksheets and necessary workbook relationships change.
Unrelated sheet XML, styles, drawings, notes and other ZIP parts are retained.
"""
import argparse
import copy
import csv
import fcntl
import hashlib
import json
import io
import os
from pathlib import Path
import posixpath
import re
import shutil
import sys
import tempfile
import xml.etree.ElementTree as ET
import zipfile

MAIN = 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'
REL = 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'
PKG = 'http://schemas.openxmlformats.org/package/2006/relationships'
CT = 'http://schemas.openxmlformats.org/package/2006/content-types'
ET.register_namespace('', MAIN)
ET.register_namespace('r', REL)
TAG = lambda local: '{'+MAIN+'}'+local
GROUP = re.compile(r'[A-Za-z][A-Za-z0-9_]{0,24}\Z')
DEGREE = re.compile(r'b([0-9]+)\Z')
BOUND = re.compile(r'<=\s*([0-9]+)\s*\(([0-9]+)\)\Z')
LOWER = re.compile(r'>=\s*([0-9]+)\Z')
INTERVAL = re.compile(r'>=\s*([0-9]+)\s*;\s*<=\s*([0-9]+)\s*\(([0-9]+)\)\Z')


def column(number):
    out = ''
    while number:
        number, digit = divmod(number-1, 26)
        out = chr(65+digit)+out
    return out


def col_number(address):
    out = 0
    for ch in re.match('[A-Z]+', address)[0]:
        out = 26*out+ord(ch)-64
    return out


def value_of(cell, strings):
    if cell is None:
        return ''
    kind = cell.get('t')
    if kind == 'inlineStr':
        return ''.join(cell.itertext())
    value = cell.find(TAG('v'))
    if value is None or value.text is None:
        return ''
    if kind == 's':
        return strings[int(value.text)]
    return value.text


def parse_cell(text):
    text = str(text).strip()
    if not text or re.fullmatch(r'[0-9]+\*', text):
        return None  # Legacy stars are unresolved, not certified bounds.
    if re.fullmatch(r'[0-9]+', text):
        return ('Q', int(text), 0)
    match = BOUND.fullmatch(text)
    if match:
        number, prime = map(int, match.groups())
        if prime < 2:
            raise ValueError('invalid bound prime: '+text)
        return ('Q', 0, 0) if number == 0 else ('bound', number, prime)
    match = LOWER.fullmatch(text)
    if match:
        return ('lower', int(match[1]), 0)
    match = INTERVAL.fullmatch(text)
    if match:
        lower, upper, prime = map(int, match.groups())
        if lower > upper or prime < 2:
            raise ValueError('invalid interval: '+text)
        return ('Q', lower, 0) if lower == upper else ('interval', lower, upper, prime)
    raise ValueError('unsupported result cell: '+repr(text))


def better(old, new, where):
    if old is None:
        return new
    if old[0] in ('lower', 'interval') or new[0] in ('lower', 'interval'):
        def bounds(value):
            if value[0] == 'Q':
                return value[1], value[1], 0
            if value[0] == 'bound':
                return 0, value[1], value[2]
            if value[0] == 'lower':
                return value[1], None, 0
            return value[1], value[2], value[3]
        a, b = bounds(old), bounds(new)
        lower = max(a[0], b[0])
        upper_candidates = [(v[1], v[2]) for v in (a, b) if v[1] is not None]
        if not upper_candidates:
            return ('lower', lower, 0)
        upper, prime = min(upper_candidates)
        if lower > upper:
            raise ValueError('conflicting lower/upper bounds at '+where)
        if lower == upper:
            return ('Q', lower, 0)
        return ('interval', lower, upper, prime) if lower else ('bound', upper, prime)
    if old[0] == new[0] == 'Q':
        if old[1] != new[1]:
            raise ValueError('conflicting rational values at '+where)
        return old
    if old[0] == 'Q':
        if old[1] > new[1]:
            raise ValueError('rational value exceeds new bound at '+where)
        return old
    if new[0] == 'Q':
        if new[1] > old[1]:
            raise ValueError('new rational value exceeds recorded bound at '+where)
        return new
    return min(old, new, key=lambda v: (v[1], v[2]))


def display(value):
    if value[0] == 'Q':
        return str(value[1])
    if value[0] == 'lower':
        return '>='+str(value[1])
    if value[0] == 'interval':
        return '>='+str(value[1])+'; <='+str(value[2])+' ('+str(value[3])+')'
    return '<='+str(value[1])+' ('+str(value[2])+')'


def records(directory, groups):
    result = {}
    for group in groups:
        if not GROUP.fullmatch(group):
            raise ValueError('unsupported group name: '+group)
        path = directory/(group+'_records.csv')
        with path.open(newline='', encoding='utf-8-sig') as stream:
            rows = csv.DictReader(stream)
            required = {'group','n','degree','space','coefficient_field','value'}
            if not required.issubset(rows.fieldnames or []):
                raise ValueError('unrecognized ledger: '+str(path))
            for row in rows:
                if row['group'] != group or row['space'] not in ('whole','full'):
                    raise ValueError('inconsistent group/space in '+str(path))
                n, k, number = int(row['n']), int(row['degree']), int(row['value'])
                if n < 1 or not 0 <= k <= 30 or number < 0:
                    raise ValueError('invalid result coordinates')
                field = row['coefficient_field']
                if field == 'Q' or number == 0:
                    value = ('Q', number, 0)
                elif re.fullmatch(r'p[0-9]+', field) and int(field[1:]) >= 2:
                    value = ('bound', number, int(field[1:]))
                else:
                    raise ValueError('unrecognized coefficient field '+field)
                key = (group+'_'+row['space'], n, k)
                result[key] = better(result.get(key), value, str(key))
    return result


class Package:
    def __init__(self, path):
        with zipfile.ZipFile(path) as z:
            self.info = {item.filename: item for item in z.infolist()}
            self.parts = {name: z.read(name) for name in z.namelist()}
        self.changed = set();self.structural=False
        self.workbook = ET.fromstring(self.parts['xl/workbook.xml'])
        self.rels = ET.fromstring(self.parts['xl/_rels/workbook.xml.rels'])
        self.types = ET.fromstring(self.parts['[Content_Types].xml'])
        self.strings = []
        if 'xl/sharedStrings.xml' in self.parts:
            self.strings = [''.join(si.itertext()) for si in ET.fromstring(self.parts['xl/sharedStrings.xml'])]
        self.sheets = {}
        targets = {x.get('Id'): x.get('Target') for x in self.rels}
        for sheet in self.workbook.find(TAG('sheets')):
            target = targets[sheet.get('{'+REL+'}id')]
            name = target.lstrip('/') if target.startswith('/') else posixpath.normpath('xl/'+target)
            self.sheets[sheet.get('name')] = name

    def put_xml(self, name, root):
        # Keep namespace declarations referenced by mc:Ignorable and similar
        # attributes, even when no XML element uses that prefix directly.
        original = self.parts.get(name)
        namespaces = {}
        # iterparse yields ('start-ns', (prefix, uri)); retain the bindings.
        if original:
            namespaces = {p:u for event,(p,u) in ET.iterparse(io.BytesIO(original),events=('start-ns',))}
        uri = root.tag[1:].split('}',1)[0]
        ET.register_namespace('', uri)
        used = {x.tag[1:].split('}',1)[0] for x in root.iter() if isinstance(x.tag,str) and x.tag.startswith('{')}
        used.update(k[1:].split('}',1)[0] for x in root.iter() for k in x.attrib if k.startswith('{'))
        for prefix,namespace in namespaces.items():
            if prefix and not re.fullmatch(r'ns[0-9]+',prefix):
                ET.register_namespace(prefix,namespace)
                if namespace not in used:
                    root.set('xmlns:'+prefix,namespace)
        self.parts[name] = ET.tostring(root, encoding='utf-8', xml_declaration=True)
        self.changed.add(name)

    def add_sheet(self, name, highest):
        self.structural=True
        if len(name) > 31:
            raise ValueError('sheet name too long')
        existing = self.workbook.find(TAG('sheets'))
        sid = max([int(x.get('sheetId')) for x in existing]+[0])+1
        indices = [int(re.fullmatch(r'xl/worksheets/sheet([0-9]+)\.xml', p)[1]) for p in self.parts if re.fullmatch(r'xl/worksheets/sheet([0-9]+)\.xml', p)]
        number = max(indices+[0])+1
        rid = 1
        used = {x.get('Id') for x in self.rels}
        while 'rId'+str(rid) in used:
            rid += 1
        key = 'rId'+str(rid)
        path = 'xl/worksheets/sheet'+str(number)+'.xml'
        ET.SubElement(existing, TAG('sheet'), {'name':name,'sheetId':str(sid),'{'+REL+'}id':key})
        ET.SubElement(self.rels, '{'+PKG+'}Relationship', {'Id':key,'Type':REL+'/worksheet','Target':'worksheets/sheet'+str(number)+'.xml'})
        ET.SubElement(self.types, '{'+CT+'}Override', {'PartName':'/'+path,'ContentType':'application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml'})
        # Use the existing matrix style, not an unrelated legends sheet.
        prototype = next((p for title,p in self.sheets.items() if re.fullmatch(r'[SD][0-9]+_(whole|full)', title)), None)
        if prototype:
            sheet = ET.fromstring(self.parts[prototype])
            for child in list(sheet):
                if child.tag not in {TAG('sheetPr'),TAG('sheetViews'),TAG('sheetFormatPr'),TAG('cols'),TAG('sheetData'),TAG('dimension')}:
                    sheet.remove(child)
            sheet.find(TAG('sheetData')).clear()
        else:
            sheet = ET.Element(TAG('worksheet'))
            views = ET.SubElement(sheet, TAG('sheetViews'))
            view = ET.SubElement(views, TAG('sheetView'), {'workbookViewId':'0','showGridLines':'0'})
            ET.SubElement(view, TAG('pane'), {'xSplit':'1','ySplit':'1','topLeftCell':'B2','activePane':'bottomRight','state':'frozen'})
            cols = ET.SubElement(sheet, TAG('cols'))
            ET.SubElement(cols,TAG('col'),{'min':'1','max':'1','width':'8','customWidth':'1'})
            ET.SubElement(cols,TAG('col'),{'min':'2','max':'32','width':'18','customWidth':'1'})
            ET.SubElement(sheet, TAG('sheetData'))
        self.sheets[name] = path
        if prototype:self.parts[path]=self.parts[prototype]
        self.put_xml(path, sheet)
        self.put_xml('xl/workbook.xml', self.workbook)
        self.put_xml('xl/_rels/workbook.xml.rels', self.rels)
        self.put_xml('[Content_Types].xml', self.types)
        if 'docProps/app.xml' in self.parts:
            app=ET.fromstring(self.parts['docProps/app.xml']);ep='http://schemas.openxmlformats.org/officeDocument/2006/extended-properties';vt='http://schemas.openxmlformats.org/officeDocument/2006/docPropsVTypes'
            titles=app.find('{'+ep+'}TitlesOfParts/{'+vt+'}vector')
            if titles is not None and [x.text for x in titles]==list(self.sheets)[:-1]:
                ET.SubElement(titles,'{'+vt+'}lpstr').text=name;titles.set('size',str(len(self.sheets)))
                pairs=app.find('{'+ep+'}HeadingPairs/{'+vt+'}vector')
                if pairs is not None:
                    for i,x in enumerate(pairs):
                        label=x.find('{'+vt+'}lpstr')
                        if label is not None and label.text=='Worksheets' and i+1<len(pairs):
                            count=pairs[i+1].find('{'+vt+'}i4')
                            if count is not None:count.text=str(len(self.sheets))
                self.put_xml('docProps/app.xml',app)
        return sheet

    def update_sheet(self, name, entries, axes):
        dirty = name not in self.sheets
        sheet = ET.fromstring(self.parts[self.sheets[name]]) if name in self.sheets else self.add_sheet(name, axes[1])
        sd = sheet.find(TAG('sheetData'))
        if sd is None:
            raise ValueError('sheetData missing: '+name)
        rows = {int(row.get('r')):row for row in sd.findall(TAG('row'))}
        cells = {c.get('r'):c for row in rows.values() for c in row.findall(TAG('c'))}
        def ensure_row(r):
            if r not in rows:
                rows[r] = ET.Element(TAG('row'), {'r':str(r)})
                before = next((i for i,x in enumerate(sd) if int(x.get('r')) > r), len(sd))
                sd.insert(before, rows[r])
            return rows[r]
        header = None
        ncol = None
        mapping = {}
        for r,row in sorted(rows.items()):
            for cell in row.findall(TAG('c')):
                if value_of(cell, self.strings).strip() == 'n':
                    header, ncol = r, col_number(cell.get('r'))
                    break
            if header is not None:
                break
            if r > 100:
                break
        new = header is None and not any(value_of(c,self.strings) for c in cells.values())
        if new:
            header, ncol = 1, 1
        if header is None:
            raise ValueError('n,b0,b1,... header not found: '+name)
        for cell in ensure_row(header).findall(TAG('c')):
            match = DEGREE.fullmatch(value_of(cell,self.strings))
            if match:
                mapping[int(match[1])] = col_number(cell.get('r'))
        header_style = next((c.get('s') for c in rows[header] if c.get('s')), None)
        body_style = next((c.get('s') for r,row in sorted(rows.items()) if r > header for c in row if c.get('s')), None)
        if new and self.sheets:
            for title,p in self.sheets.items():
                if title != name and re.fullmatch(r'[SD][0-9]+_(whole|full)',title):
                    proto = ET.fromstring(self.parts[p]).find(TAG('sheetData'))
                    if proto is not None:
                        header_style = next((c.get('s') for row in proto for c in row if c.get('s')),header_style)
                        body_style = next((c.get('s') for row in proto if int(row.get('r','0'))>1 for c in row if c.get('s')),body_style)
                    break
        def write(r,c,value,style=None):
            nonlocal dirty
            dirty=True
            address = column(c)+str(r)
            cell = cells.get(address)
            if cell is None:
                cell = ET.Element(TAG('c'), {'r':address})
                if style is not None:
                    cell.set('s',style)
                row = ensure_row(r)
                at = next((i for i,x in enumerate(row) if col_number(x.get('r')) > c),len(row))
                row.insert(at,cell);cells[address]=cell
            if cell.find(TAG('f')) is not None:
                raise ValueError('refusing to overwrite formula '+name+'!'+address)
            for child in list(cell):
                if child.tag in {TAG('v'),TAG('is'),TAG('f')}:
                    cell.remove(child)
            cell.attrib.pop('t',None)
            text = str(value)
            if re.fullmatch(r'[0-9]+',text) and len(text) <= 15:
                ET.SubElement(cell,TAG('v')).text=text
            else:
                cell.set('t','inlineStr');ET.SubElement(ET.SubElement(cell,TAG('is')),TAG('t')).text=text
        if new:
            write(header,ncol,'n',header_style)
        highest = max(max(mapping,default=-1),axes[1])
        for k in range(highest+1):
            if k not in mapping:
                c=ncol+k+1;old=cells.get(column(c)+str(header))
                if old is not None and value_of(old,self.strings):
                    raise ValueError('new Betti column would overwrite header in '+name)
                mapping[k]=c;write(header,c,'b'+str(k),header_style);self.structural=True
        existing_weights={}
        for r,row in rows.items():
            if r <= header:
                continue
            value=value_of(cells.get(column(ncol)+str(r)),self.strings)
            if value:
                if not re.fullmatch(r'[0-9]+',value) or int(value)<1:
                    continue
                n=int(value)
                if n in existing_weights:
                    raise ValueError('duplicate n in '+name)
                if r != header+n:
                    raise ValueError('expected n on row n+header in '+name+'; original workbook unchanged')
                existing_weights[n]=r
        max_n=max([axes[0]]+list(existing_weights))
        for n in range(1,max_n+1):
            r=header+n;address=column(ncol)+str(r);old=cells.get(address)
            if old is not None and value_of(old,self.strings) not in ('',str(n)):
                raise ValueError('new n row would overwrite content in '+name)
            if old is None or not value_of(old,self.strings):
                write(r,ncol,n,body_style);self.structural=True
        changed=0
        for (n,k),incoming in sorted(entries.items()):
            r,c=header+n,mapping[k];address=column(c)+str(r);old=cells.get(address)
            if old is not None and old.find(TAG('f')) is not None:
                raise ValueError('formula in result cell '+name+'!'+address)
            current=parse_cell(value_of(old,self.strings));best=better(current,incoming,name+'!'+address)
            if current != best or value_of(old,self.strings) != display(best):
                write(r,c,display(best),body_style);changed+=1
        dim=sheet.find(TAG('dimension'))
        right=max([col_number(a) for a in cells]+list(mapping.values()));ref='A1:'+column(right)+str(max(max(rows),header+max_n))
        if dim is not None:
            dim.set('ref',ref)
        af=sheet.find(TAG('autoFilter'))
        if af is not None:
            af.set('ref',column(ncol)+str(header)+':'+column(max(mapping.values()))+str(header+max_n))
        widths={c:len('b'+str(k))+3 for k,c in mapping.items()}
        for (n,k),incoming in entries.items():
            address=column(mapping[k])+str(header+n)
            text=value_of(cells.get(address),self.strings)
            widths[mapping[k]]=max(widths.get(mapping[k],0),min(80,len(text)+3))
        cols=sheet.find(TAG('cols'))
        if cols is None:
            cols=ET.Element(TAG('cols'));sheet.insert(list(sheet).index(sd),cols)
        if cols is not None:
            for c,needed in widths.items():
                covered=False
                for item in list(cols):
                    if int(item.get('min'))<=c<=int(item.get('max')):covered=True
                    lo,hi=int(item.get('min')),int(item.get('max'))
                    if lo<=c<=hi and float(item.get('width','8.43'))<needed:
                        dirty=True
                        at=list(cols).index(item);cols.remove(item);pieces=[]
                        if lo<c:
                            before=copy.deepcopy(item);before.set('max',str(c-1));pieces.append(before)
                        middle=copy.deepcopy(item);middle.set('min',str(c));middle.set('max',str(c));middle.set('width',str(needed));middle.set('customWidth','1');pieces.append(middle)
                        if c<hi:
                            after=copy.deepcopy(item);after.set('min',str(c+1));pieces.append(after)
                        for offset,piece in enumerate(pieces):cols.insert(at+offset,piece)
                        break
                if not covered:
                    dirty=True
                    item=ET.Element(TAG('col'),{'min':str(c),'max':str(c),'width':str(max(26,needed)),'customWidth':'1'})
                    at=next((i for i,x in enumerate(cols) if int(x.get('min'))>c),len(cols));cols.insert(at,item)
        if dirty:self.put_xml(self.sheets[name],sheet)
        return changed

    def save(self, path):
        with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
            for name,content in self.parts.items():
                if name in self.info:
                    z.writestr(self.info[name],content)
                else:
                    z.writestr(name,content)
        with zipfile.ZipFile(path) as z:
            if z.testzip() is not None:
                raise ValueError('workbook ZIP integrity check failed')


def update(directory,destination,groups,template):
    destination=destination.resolve();directory=directory.resolve()
    destination.parent.mkdir(parents=True,exist_ok=True)
    with destination.with_name(destination.name+'.lock').open('a+b') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        exists=destination.exists()
        if not exists:
            groups=sorted(p.name[:-12] for p in directory.glob('*_records.csv'))
        source=destination if exists else template
        if not source.is_file():
            raise ValueError('XLSX template not found: '+str(source))
        original=source.read_bytes();signature=hashlib.sha256(original).digest()
        package=Package(source);incoming=records(directory,groups);sheets={}
        for (sheet,n,k),v in incoming.items():
            sheets.setdefault(sheet,{})[n,k]=v
        axes={}
        for sheet,n,k in incoming:
            group=sheet.rsplit('_',1)[0];previous=axes.get(group,(0,-1));axes[group]=(max(previous[0],n),max(previous[1],k))
        for group in axes:
            for space in ['full','whole']:sheets.setdefault(group+'_'+space,{})
        changed=0
        for name in sorted(sheets,key=lambda x:(x.rsplit('_',1)[0],x.endswith('_whole'))):
            changed+=package.update_sheet(name,sheets[name],axes[name.rsplit('_',1)[0]])
        if exists and not changed and not package.structural:
            return {'workbook':str(destination),'changed_cells':0,'sheets':len(sheets)}
        fd,tmp=tempfile.mkstemp(prefix='.'+destination.stem+'.',suffix='.xlsx',dir=destination.parent);os.close(fd)
        try:
            package.save(tmp)
            if exists and hashlib.sha256(destination.read_bytes()).digest()!=signature:
                raise ValueError('workbook changed during update; CSV records are retained')
            backup=destination.with_name(destination.name+'.bak')
            if exists and not backup.exists():
                shutil.copy2(destination,backup)
            with open(tmp,'rb') as f:os.fsync(f.fileno())
            os.replace(tmp,destination)
        finally:
            Path(tmp).unlink(missing_ok=True)
        return {'workbook':str(destination),'changed_cells':changed,'sheets':len(sheets)}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--combined-dir',type=Path,default=Path('combined-results'))
    p.add_argument('--xlsx',type=Path)
    p.add_argument('--group',action='append',default=[])
    p.add_argument('--all',action='store_true')
    p.add_argument('--template',type=Path,default=Path(__file__).resolve().parents[1]/'templates/Hurwitz_homology.xlsx')
    p.add_argument('--quiet',action='store_true')
    args=p.parse_args();groups=args.group
    if args.all or not groups:
        groups=sorted(p.name[:-12] for p in args.combined_dir.glob('*_records.csv'))
    if not groups:
        raise ValueError('no committed result ledgers found')
    result=update(args.combined_dir,args.xlsx or args.combined_dir/'Hurwitz_homology.xlsx',groups,args.template)
    if not args.quiet:
        print('XLSX_SAVED '+json.dumps(result),flush=True)

if __name__=='__main__':
    try:main()
    except KeyboardInterrupt:
        print('XLSX_INTERRUPTED committed CSV records are retained',file=sys.stderr);sys.exit(130)
    except Exception as e:
        print('XLSX_ERROR '+str(e)+'; workbook unchanged, CSV records retained',file=sys.stderr);sys.exit(1)
