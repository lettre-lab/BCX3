import pandas as pd
import gzip
import argparse

def parse_args():
    parser = argparse.ArgumentParser(description='Get lead Commands:')
    parser.add_argument('--raw', type=str, default=None, help='path to summary statistics', required=True)
    parser.add_argument('--save', type=str, default=None, help='path to save results', required=True)
    parser.add_argument('--gwp', type=float, default=5e-8, help='genome-wide significant p-value')
    parser.add_argument('--dist', type=int, default=1e6, help='distance between leads')
    parser.add_argument('--pcol', type=str, default=None, help='p-value', required=True)
    parser.add_argument('--chr', type=str, default=None, help='CHR', required=True)
    parser.add_argument('--pos', type=str, default=None, help='POS', required=True)
    parser.add_argument('--a1', type=str, default=None, help='A1', required=True)
    parser.add_argument('--a2', type=str, default=None, help='A2', required=True)
    args = parser.parse_args()
    return args

def get_lead(args):
    leads = []
    target = None
    distance = int(args.dist)
    with gzip.open(args.raw, 'rt') as ss:
        header = next(ss).strip().split()
        for line in ss:
            ll = dict(zip(header, line.strip().split()))
            ll_chr = str(ll[args.chr])  # Ensure chromosome is treated as a string
            ll_pos = int(ll[args.pos])  # Ensure position is an integer
            ll_pval = float(ll[args.pcol])  # Convert p-value column

            # filter p-value
            if ll_pval < args.gwp:
                if target is None:
                    target = ll
                else:
                    target_chr = str(target[args.chr])
                    target_pos = int(target[args.pos])

                    if ll_chr != target_chr or target_pos - ll_pos > distance:
                        leads.append(target)
                        target = ll
                    else:
                        if ll_pval <= float(target[args.pcol]):
                            target = ll

    if target is not None:  # Ensure the last target is added
        leads.append(target)
    return leads

if __name__ == '__main__':
    args = parse_args()
    leads = get_lead(args)
    df_lead = pd.DataFrame(leads)
    df_lead.to_csv(args.save, sep='\t', index=False, header=True)
    df_gtf = df_lead[[args.chr]].copy()
    df_gtf.loc[:, 'start'] = (df_lead[args.pos].astype(int) - args.dist/2).astype(int)
    df_gtf.loc[:, 'end'] = (df_lead[args.pos].astype(int) + args.dist/2).astype(int)
    df_gtf.loc[df_gtf['start'] < 0, 'start'] = 0
    df_gtf.to_csv('{}.gtf'.format(args.save), sep='\t', index=False, header=False)
