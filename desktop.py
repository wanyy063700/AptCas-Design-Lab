"""Primary desktop entry point; historical tools remain available."""
import argparse
from aptcas import __version__

def main(argv=None):
    p=argparse.ArgumentParser(description='AptCas Design Lab desktop')
    p.add_argument('--version',action='version',version=__version__)
    p.add_argument('--english-labels',action='store_true',help='English preview: main labels and offset dialog; some messages and legacy tools remain Chinese.')
    args=p.parse_args(argv)
    from studio_lab import StudioApp
    StudioApp(english_labels=args.english_labels).mainloop()

if __name__=='__main__':main()
