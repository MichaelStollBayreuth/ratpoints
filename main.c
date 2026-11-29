/***********************************************************************
 * ratpoints-3.2.0                                                     *
 *  - A program to find rational points on hyperelliptic curves        *
 * Copyright (C) 2008, 2009, 2022, 2026  Michael Stoll                 *
 *                                                                     *
 * This program is free software: you can redistribute it and/or       *
 * modify it under the terms of the GNU Lesser General Public License  *
 * as published by the Free Software Foundation, either version 2.1 of *
 * the License, or (at your option) any later version.                 *
 *                                                                     *
 * This program is distributed in the hope that it will be useful,     *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of      *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the       *
 * GNU Lesser General Public License for more details.                 *
 *                                                                     *
 * You should have received a copy of version 2.1 of the GNU Lesser    *
 * General Public License along with this program.                     *
 * If not, see <http://www.gnu.org/licenses/>.                         *
 ***********************************************************************/

/***********************************************************************
 * main.c                                                              *
 *                                                                     *
 * Main program file for the ratpoints executable                      *
 *                                                                     *
 * Michael Stoll, May 27, 2009; Jan 7-18, 2022; Sep 6-21, 2026         *
 ***********************************************************************/

#include <stdlib.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <math.h>

#include "ratpoints.h"

/**************************************************************************
 * define                                                                 *
 **************************************************************************/

#define RATPOINTS_VERSION \
  "This is ratpoints-" RATPOINTS_VERSION_STRING \
  " Copyright (C) 2008,2009,2022,2023,2026 by Michael Stoll.\n\n" \
  "This program comes with ABSOLUTELY NO WARRANTY.\n" \
  "This is free software, and you are welcome to redistribute it under the\n" \
  "terms of the GNU Lesser General Public License version 2.1 or later.\n\n" \
  "Please acknowledge use of this program in published work.\n\n"

/**************************************************************************
 * global variables                                                       *
 **************************************************************************/

mpz_t *c;             /* The coefficients of f, one per word of the list */
long num_c;           /* the entries of c */
mpz_t tmp, tmp2;      /* for intermediate results with gmp integers */

int quiet;            /* A flag saying whether to suppress messages */
int one_point;        /* A flag saying if one point is enough */
int points_at_infty;  /* A flag saying if we should look for points at infty */
int no_output;        /* A flag that indicates that no points should be printed */
char *print_format;   /* The printf format for printing points */
char *string_before;  /* String to be printed before the points */
char *string_between; /* String to be printed between the points */
char *string_after;   /* String to be printed after the points */

ratpoints_interval *domain;
                      /* This contains the intervals representing the search region */

/* An end of a search interval as the command line gives it, exactly: inf is
 * -1 for -infinity, +1 for +infinity and 0 for the rational number q */
typedef struct {int inf; mpq_t q;} exact_end;

exact_end *ends;
                      /* The ends of the intervals of the command line:
                         ends[2*i] <= x <= ends[2*i+1] for the i-th */
long num_ends;        /* the entries of ends */

char *usage_str =
    "Usage: ratpoints 'a_0 a_1 ... a_n' max_height\n"
    "                 [-dl low_den] [-du up_den]\n"
    "                 [-f format] [-fs str] [-fm str] [-fe str] [-y] [-Y]\n"
    "                 [[-l low1] -u up1 ... -l lown [-u upn]]\n"
    "                 [-n num_primes1] [-N num_primes2] [-p max_primes]\n"
    "                 [-r survivors_per_word] [-R extra_primes] [-U words]\n"
    "                 [-C table_cost] [-A adapt]\n"
    "                 [-P stage3_primes] [-Q stage3_cost] [-W check_cost]\n"
    "                 [-F max_forbidden] [-t threads] [-s] [-S [iter]]\n"
    "                 [-q] [-v] [-z] [-Z] [-1] [-i] [-I]\n"
    "                 [-k] [-K] [-j] [-J] [-x] [-X]\n"
    "       In place of the list of the a_i, @file reads it from a file\n"
    "       and @- from standard input.\n\n";

/**************************************************************************
 * prototypes                                                             *
 **************************************************************************/

int read_input(long, char *argv[], ratpoints_args*);
char *read_coeff_file(char*);
char *scan_mpz(char*, mpz_t);
int scan_long(char*, long*);
int scan_double(char*, double*);
int scan_end(char*, int, exact_end*, double*);
void join_intervals(ratpoints_args*);
void print_poly(mpz_t*, long);
void print_string(char*);
void message(long n, long total, ratpoints_args *args);
void error(long);
int exit_status(int);

/**************************************************************************
 * function that processes the points                                     *
 **************************************************************************/

/* structure containing data to be passed to the point-processing function */
typedef struct {int print_between; int no_output; int one_point;
                int points_at_infty; int no_y; char *pf;
                char* string_before; char *string_between;
                long num_inter; exact_end *ends;} data;

/* The sign of the end e minus x = a/b, for b > 0. */
static int cmp_end_x(const exact_end *e, long a, long b)
{
  if(e->inf) { return(e->inf); }
  return(mpq_cmp_si(e->q, a, (unsigned long)b));
}

/* Whether x = a/b, b > 0, lies in one of the n intervals with the ends
 * e[2*i] <= x <= e[2*i+1], which are increasing and disjoint: the first
 * interval that does not end below x must hold it, and a binary search
 * finds that one. */
static int in_region(long a, long b, const exact_end *e, long n)
{
  long lo = 0, hi = n;

  while(lo < hi)
  { long mid = lo + (hi - lo)/2;

    if(cmp_end_x(&e[2*mid+1], a, b) < 0) { lo = mid + 1; }
    else { hi = mid; }
  }
  return(lo < n && cmp_end_x(&e[2*lo], a, b) <= 0);
}

int process(long a, long b, const mpz_t y, void *info0, int *quit)
{ data *info = (data *)info0;
  char *fmt = info->pf;
  if(b == 0 && !(info->points_at_infty)) return(0);
  /* The library searches intervals whose ends are the doubles next to the
   * ends of the command line, outward (see scan_end and join_intervals), so
   * it can find a point just beyond an end; such a point is not in the
   * search region, and it is passed over as if the library had not found
   * it: it is not counted, and it does not stop the search under -1.  The
   * points at infinity have no x-coordinate and are reported whatever the
   * intervals. */
  if(b != 0 && info->num_inter > 0
     && !in_region(a, b, info->ends, info->num_inter))
  { return(0); }
  *quit = info->one_point;
  if(info->no_output) return(1);
  if(info->print_between) { print_string(info->string_between); }
  else { print_string(info->string_before); info->print_between = 1; }
  while(*fmt)
  { char c = *fmt++;
    switch(c)
    { case '%':
        c = *fmt++;
        switch(c)
        { case 0: putchar('%'); fflush(stdout); return(1);
          case 'x': printf("%ld", a); break;
          case 'y': if(info->no_y)
                    { putchar('%'); putchar('y'); }
                    else
                    { mpz_out_str((FILE *)NULL, 10, y); }
                    break;
          case 'z': printf("%ld", b); break;
          default: putchar('%'); putchar(c); break;
        }
        break;
      case '\\':
        c = *fmt++;
        switch(c)
        { case 0: putchar('\\'); fflush(stdout); return(1);
          case 't': printf("\t"); break;
          case 'n': printf("\n"); break;
          case '\\': putchar('\\'); break;
          case '%': putchar('%'); break;
          default: putchar('\\'); putchar(c); break;
        }
        break;
      default: putchar(c); break;
  } }
  fflush(stdout);
  return(1);
}

/**************************************************************************
 * main                                                                   *
 **************************************************************************/

int main(int argc, char *argv[])
{
  long total;
  int before_printed; /* whether process has printed string_before */
  ratpoints_args args;

  /* the arrays c, ends and domain are sized and initialized by read_input */
  mpz_init(tmp); mpz_init(tmp2);;

  /* read input */
  if(argc < 3) { error(2); }
  if(read_input(argc-1, &argv[0], &args))
  { message(1, 0, &args);
    return(exit_status(0));
  }
  if(!quiet)
  { message(0, 0, &args);
    message(5, args.degree, &args);
    if(!(args.flags & RATPOINTS_VERBOSE))
    { message(6, args.height, &args); printf("\n"); }
  }
  /* use default array size */
  args.array_size = RATPOINTS_ARRAY_SIZE;

  if(!quiet && args.num_inter > 0) message(3, 0, &args);

  /* typedef struct {int print_between; int no_output; int one_point;
                     int points_at_infty; int no_y; char *pf;
                     char* string_before; char *string_between;
                     long num_inter; exact_end *ends;} data; */

  /* initialize data structure to be passed to process... */
  { data *info = malloc(sizeof(data));

    if(info == NULL) { error(10); }
    info->print_between   = 0;
    info->no_output       = no_output;
    info->pf              = print_format;
    info->one_point       = one_point;
    info->points_at_infty = points_at_infty;
    info->string_before   = string_before;
    info->string_between  = string_between;
    info->no_y            = args.flags & (RATPOINTS_NO_CHECK | RATPOINTS_NO_Y);
    /* process() checks the points against the intervals of the command
     * line, if there are any; the library is given their ends as doubles,
     * and two intervals whose doubles meet as one */
    info->num_inter       = args.num_inter;
    info->ends            = &ends[0];
    join_intervals(&args);

    /* ...and call find_points */
    total = find_points(&args, process, (void *)info);
    before_printed = info->print_between;
    /* clean up */
    free(info);
  }
  if(total < 0) /* error signaled by find_points? */
  { mpz_clear(tmp); mpz_clear(tmp2);
    if(total == RATPOINTS_NON_SQUAREFREE) error(8);
    if(total == RATPOINTS_NO_MEMORY && args.sturm >= 0)
    { /* error 10 with a hint: at a large degree the Sturm sequence is by
       * far the largest thing the library allocates, and -s does without
       * it */
      printf("\nNot enough memory.\n\n");
      printf("At large degree, the option -s saves memory ");
      printf("(no Sturm sequence).\n\n");
      exit(exit_status(10));
    }
    if(total == RATPOINTS_NO_MEMORY) error(10);
    error(9);
  }
  /* process prints string_before before the first point it prints;
   * if it printed none (there was no point, or -z suppressed them),
   * print string_before now, in place of the points. */
  if(!before_printed) { print_string(string_before); }
  /* terminate the output of the points */
  print_string(string_after);
  if(!quiet)
  { if(!(args.flags & RATPOINTS_VERBOSE))
    { printf("\n\n");
      message(4, 0, &args);
      message(7, 0, &args);
      message(8, 0, &args);
    }
    message(2, total, &args);
  }

  /* clear multi-precision integer variables */
  mpz_clear(tmp); mpz_clear(tmp2);
  { long n;
    for(n = 0; n < num_c; n++) { mpz_clear(c[n]); }
    for(n = 0; n < num_ends; n++) { mpq_clear(ends[n].q); }
  }
  free(c); free(ends); free(domain);
  return(exit_status(0));
}

/**************************************************************************
 * procedures                                                             *
 **************************************************************************/

/**************************************************************************
 * get at the input                                                       *
 **************************************************************************/

/* The end that stands for a missing first -l (negated) or last -u: the
 * height bound as a double, rounded up when it is not one, so that the
 * interval holds every x = a/b with |a| <= height (the library takes the
 * ends of the intervals exactly). */
static double height_end(long height)
{ double h = (double)height;

  if(h < 9223372036854775808.0 && (long)h < height)
  { h = nextafter(h, HUGE_VAL); }
  return(h);
}

/* The sign of the end e minus the end f; two infinities of one sign are
 * equal. */
static int cmp_end(const exact_end *e, const exact_end *f)
{
  if(e->inf || f->inf) { return(e->inf - f->inf); }
  return(mpq_cmp(e->q, f->q));
}

int read_input(long argc, char *argv[], ratpoints_args *args)
{
  int l_seen = 0;     /* flag for dealing with -l -u */
  long num_inter = 0; /* number of positivity intervals */

  /* Initialize args */
  /* typedef struct {mpz_t *cof; long degree; long height;
                    ratpoints_interval *domain; long num_inter;
                    long b_low; long b_high; long sp1; long sp2;
                    double ratio1; double ratio2; long array_size;
                    long sturm; long num_primes; long max_forbidden;
                    unsigned int flags; ...}
            ratpoints_args;
  */
  args->cof           = NULL; /* c, once the words of the list are counted */
  args->degree        = 0;
  args->height        = 0;
  args->domain        = NULL; /* domain, before the options are read */
  args->num_inter     = 0;  /* No interval up to now */
  args->b_low         = 1;  /* denominators go from 1 to h */
  args->b_high        = -1;
  args->sp1           = -1; /* negative: choose from the curve */
  args->sp2           = -1; /* negative: choose from the curve */
  args->survivors_per_word = -1.0; /* negative: compiled-in default */
  args->sp2_extra     = -1; /* negative: compiled-in default */
  args->sp2_u0        = -1.0; /* negative: compiled-in default */
  args->cost_table    = -1.0; /* negative: compiled-in default */
  args->adapt         = -1; /* negative: adapt when free to */
  args->sp3_extra     = -1; /* negative: choose from the curve */
  args->sp3_per_denom = -1.0; /* negative: compiled-in default */
  args->check_cost    = -1.0; /* negative: estimate it from the curve */
  args->array_size    = RATPOINTS_ARRAY_SIZE;    /* default */
  args->sturm         = RATPOINTS_DEFAULT_STURM; /* default */
  args->num_primes    = -1; /* gives default value */
  args->max_forbidden = -1; /* gives default value */
  args->num_threads   = 1;  /* sieve on this thread; see -t */
  args->flags         = 0;  /* do the check by default */
                            /* list y-coordinates by default */
                            /* allow reversal of polynomial */
                            /* use Jacobi symbol test */

  /* read coefficients: integers separated by white space (see scan_mpz),
   * at most RATPOINTS_MAX_DEGREE + 1 of them, since the library takes no
   * larger degree.  Each word is read into an entry of c of its own, so
   * that a list with something in it that is not an integer is refused
   * as such, however long it is.  The list is the first argument, or, when
   * that is @path, the contents of the file that path names (@- for
   * standard input; see read_coeff_file), which are freed once the
   * coefficients are read. */
  { char *s = argv[1];
    char *list = NULL; /* the contents of the file of @path */
    long num_words = 0; /* the words of the list */
    long n = 0; /* the number of integers read */
    long k;

    if(*s == '@')
    { list = read_coeff_file(s + 1);
      s = list;
    }
    /* count the words of the list, the runs of characters that are not
     * white space: c gets an entry for each, and one for an empty list */
    { char *t = s;

      for(;;)
      { while(isspace((unsigned char)*t)) { t++; }
        if(*t == 0) { break; }
        num_words++;
        while(*t != 0 && !isspace((unsigned char)*t)) { t++; }
      }
    }
    num_c = (num_words > 0) ? num_words : 1;
    c = calloc(num_c, sizeof(mpz_t));
    if(c == NULL) { error(10); }
    for(k = 0; k < num_c; k++) { mpz_init(c[k]); }
    args->cof = c;
    for(;;)
    { while(isspace((unsigned char)*s)) { s++; }
      if(*s == 0) { break; }
      s = scan_mpz(s, c[n]); /* a scan takes one word, so n < num_words */
      if(s == NULL) { error(11); }
      n++;
    }
    free(list);
    if(n > RATPOINTS_MAX_DEGREE + 1) { error(3); }
    if(n <= 1) { error(5); }
    args->degree = n - 1;
  }

  /* read height bound */
  if(!scan_long(argv[2], &(args->height)) || args->height < 1)
  { error(4); }
  args->b_high = args->height;

  /* Set global variables to their default values */
  no_output       = 0;    /* print points by default */
  quiet           = 0;    /* don't be quiet */
  one_point       = 0;    /* look for all points */
  points_at_infty = 1;    /* also find points at infinity */
  print_format    = NULL;
  string_before   = NULL;
  string_between  = NULL;
  string_after    = NULL;

  /* The arrays of the search intervals, sized by the number of intervals
   * that the options can give at most.  num_inter is advanced after a -u
   * and the number after it, or, for a last interval without -u, after its
   * -l and the number after it, so that each interval has two words of the
   * options of its own; and the entries of the interval num_inter are
   * written only once its option and the number after it have been read.
   * So the argc - 2 words of the options, argv[3] to argv[argc], give at
   * most (argc - 2)/2 intervals, with two entries of ends each.  domain
   * has in addition the degree entries that the library asks for, since it
   * writes there the region it searches, the intervals cut down to where f
   * is positive.  Each array gets at least one entry (domain since the
   * degree is at least 1), every entry starts as 0, and the rational
   * numbers are initialized. */
  { long max_inter, num_domain, k;

    max_inter = (argc - 2)/2;
    num_ends = (max_inter > 0) ? 2*max_inter : 1;
    num_domain = max_inter + args->degree;
    ends = calloc(num_ends, sizeof(exact_end));
    if(ends == NULL) { error(10); }
    for(k = 0; k < num_ends; k++) { mpq_init(ends[k].q); }
    domain = calloc(num_domain, sizeof(ratpoints_interval));
    if(domain == NULL) { error(10); }
    args->domain = domain;
  }

  /* recognize optional args */
  { long i = 3;
    while(i <= argc)
    {
      if(*(argv[i]) != '-') { error(6); }
      switch(argv[i][1])
      { case 'l': /* lower interval endpoint */
          if(argc == i) error(7);
          i++;
          if(l_seen) { error(7); } /* -l -l */
          if(!scan_end(argv[i], -1, &ends[2*num_inter],
                       &domain[num_inter].low))
          { error(7); }
          /* the ends are compared as the numbers they are, not as their
           * doubles */
          if(num_inter > 0
             && cmp_end(&ends[2*num_inter-1], &ends[2*num_inter]) >= 0)
          { error(7); }
          i++;
          l_seen = 1;
          break;
        case 'u': /* upper interval endpoint */
          if(argc == i) { error(7); }
          i++;
          if(!l_seen)
          { if(num_inter == 0)
            { domain[0].low = -height_end(args->height); ends[0].inf = -1; }
            else { error(7); } /* -u -u */
          }
          if(!scan_end(argv[i], 1, &ends[2*num_inter+1],
                       &domain[num_inter].up))
          { error(7); }
          /* a first interval with no -l that ends below -height holds no
           * x = a/b of the search, and it is made [-infinity, u], which is
           * what a missing first -l stands for, rather than turned around,
           * which the library would refuse */
          if(!l_seen && domain[num_inter].up < domain[num_inter].low)
          { domain[num_inter].low = -HUGE_VAL; }
          if(cmp_end(&ends[2*num_inter], &ends[2*num_inter+1]) > 0)
          { error(7); }
          i++;
          l_seen = 0;
          num_inter++;
          break;
        case 'p': /* max number of primes used */
          if(argc == i) { error(6); }
          i++;
          if(!scan_long(argv[i], &(args->num_primes))) { error(6); }
          i++;
          break;
        case 'F': /* max number of "forbidden divisors of denominator" */
          if(argc == i) { error(6); }
          i++;
          if(!scan_long(argv[i], &(args->max_forbidden))) { error(6); }
          i++;
          break;
        case 't': /* sieving threads; 0: as many as there are processors */
          if(argc == i) { error(6); }
          i++;
          if(!scan_long(argv[i], &(args->num_threads))) { error(6); }
          if(args->num_threads == 0) { args->num_threads = -1; }
          i++;
          break;
        case 'n': /* number of primes used for first stage of sieving */
          if(argc == i) { error(6); }
          i++;
          if(!scan_long(argv[i], &(args->sp1))) { error(6); }
          i++;
          break;
        case 'N': /* number of primes used for sieving altogether */
          if(argc == i) { error(6); }
          i++;
          if(!scan_long(argv[i], &(args->sp2))) { error(6); }
          i++;
          break;
        case 'r': /* the survivors of the first stage per 64-bit word swept
                   * that one more modulus has to remove, for a modulus that
                   * costs one AND per word; decides sp1 when -n is absent
                   * (ratpoints.h, RATPOINTS_SURVIVORS_PER_WORD) */
          if(argc == i) { error(6); }
          i++;
          if(!scan_double(argv[i], &(args->survivors_per_word)))
          { error(6); }
          i++;
          break;
        case 'R': /* how many primes to add to sp1 to get sp2, when -N is
                   * absent */
          if(argc == i) { error(6); }
          i++;
          if(!scan_long(argv[i], &(args->sp2_extra))) { error(6); }
          i++;
          break;
        case 'U': /* the number of numerator words at which a second-stage
                   * prime pays for setting itself up; scales -R down for
                   * short runs.  Zero leaves -R flat */
          if(argc == i) { error(6); }
          i++;
          if(!scan_double(argv[i], &(args->sp2_u0))) { error(6); }
          i++;
          break;
        case 'A': /* how much of the choice to correct during the run from
                   * what the sieve is doing: 0 none, 1 (the default) the
                   * third stage, 2 the second stage as well */
          if(argc == i) { error(6); }
          i++;
          if(!scan_long(argv[i], &(args->adapt))) { error(6); }
          i++;
          break;
        case 'C': /* what building one row of a sieve table costs, in units
                   * of one first-stage AND per word; zero ranks the primes
                   * by what they say alone */
          if(argc == i) { error(6); }
          i++;
          if(!scan_double(argv[i], &(args->cost_table))) { error(6); }
          i++;
          break;
        case 'P': /* how many primes the third stage adds to sp2; negative
                   * means choose it from the curve */
          if(argc == i) { error(6); }
          i++;
          if(!scan_long(argv[i], &(args->sp3_extra))) { error(6); }
          i++;
          break;
        case 'Q': /* what one third-stage prime costs per denominator, as a
                   * fraction of one exact check; decides -P when it is
                   * absent */
          if(argc == i) { error(6); }
          i++;
          if(!scan_double(argv[i], &(args->sp3_per_denom))) { error(6); }
          i++;
          break;
        case 'W': /* what one exact check costs, in rdtsc cycles; negative
                   * means estimate it from the degree and the coefficients,
                   * and 306 is the value for a degree-6 curve with small
                   * coefficients */
          if(argc == i) { error(6); }
          i++;
          if(!scan_double(argv[i], &(args->check_cost))) { error(6); }
          i++;
          break;
        case 'f': /* printing format */
          switch(argv[i][2])
          { case 0: /* just -f */
              if(argc == i) { error(6); }
              i++;
              { long l = strlen(argv[i]);
                print_format = malloc((l+1)*sizeof(char));
                if(print_format == NULL) { error(10); }
                strcpy(print_format, argv[i]);
              }
              i++;
              break;
            case 's': /* starting string */
              if(argc == i) { error(6); }
              i++;
              { long l = strlen(argv[i]);
                string_before = malloc((l+1)*sizeof(char));
                if(string_before == NULL) { error(10); }
                strcpy(string_before, argv[i]);
              }
              i++;
              break;
            case 'm': /* in-between string */
              if(argc == i) { error(6); }
              i++;
              { long l = strlen(argv[i]);
                string_between = malloc((l+1)*sizeof(char));
                if(string_between == NULL) { error(10); }
                strcpy(string_between, argv[i]);
              }
              i++;
              break;
            case 'e': /* ending string */
              if(argc == i) { error(6); }
              i++;
              { long l = strlen(argv[i]);
                string_after = malloc((l+1)*sizeof(char));
                if(string_after == NULL) { error(10); }
                strcpy(string_after, argv[i]);
              }
              i++;
              break;
            default: { error(6); }
          }
          break;
        case 'q': /* quiet */
          quiet = 1;
          i++;
          break;
        case 'v': /* verbose */
          args->flags |= RATPOINTS_VERBOSE;
          i++;
          break;
        case 'j': /* do not use Jacobi symbol */
          args->flags |= RATPOINTS_NO_JACOBI;
          i++;
          break;
        case 'J': /* do use Jacobi symbol */
          args->flags &= ~RATPOINTS_NO_JACOBI;
          i++;
          break;
        case 'k': /* keep: do not reverse polynomial */
          args->flags |= RATPOINTS_NO_REVERSE;
          i++;
          break;
        case 'K': /* allow reversal of polynomial */
          args->flags &= ~RATPOINTS_NO_REVERSE;
          i++;
          break;
        case 'x': /* no check */
          args->flags |= RATPOINTS_NO_CHECK;
          i++;
          break;
        case 'X': /* do check points */
          args->flags &= ~RATPOINTS_NO_CHECK;
          i++;
          break;
        case 'y': /* print only x-coordinates */
          args->flags |= RATPOINTS_NO_Y;
          i++;
          break;
        case 'Y': /* print all points */
          args->flags &= ~RATPOINTS_NO_Y;
          i++;
          break;
        case 'z': /* no output */
          no_output = 1;
          i++;
          break;
        case 'Z': /* output the points */
          no_output = 0;
          i++;
          break;
        case '1': /* only one point */
          one_point = 1;
          i++;
          break;
        case 'i': /* no points at infty */
          points_at_infty = 0;
          i++;
          break;
        case 'I': /* print points at infty */
          points_at_infty = 1;
          i++;
          break;
        case 's': /* don't use Sturm sequence computation */
          args->sturm = -1;
          i++;
          break;
        case 'S': /* Sturm sequence */
          args->sturm = RATPOINTS_DEFAULT_STURM;
          i++;
          if(i <= argc && argv[i][0] != '-')
          { if(!scan_long(argv[i], &(args->sturm))) { error(6); }
            i++;
          }
          break;
        case 'd': /* Bounds for denom */
          switch(argv[i][2])
          { case 'l': /* lower bound */
              if(argc == i) { error(6); }
              i++;
              if(!scan_long(argv[i], &(args->b_low))) { error(6); }
              i++;
              break;
            case 'u': /* upper bound */
              if(argc == i) { error(6); }
              i++;
              if(!scan_long(argv[i], &(args->b_high))) { error(6); }
              i++;
              break;
            default: { error(6); }
          }
          break;
        default: { error(6); }
  } } }
  if(l_seen)
  /* complete last interval; one that starts above the height bound holds no
   * x = a/b of the search, and it is made [l, +infinity] rather than turned
   * around, which the library would refuse */
  { domain[num_inter].up = height_end(args->height);
    if(domain[num_inter].up < domain[num_inter].low)
    { domain[num_inter].up = HUGE_VAL; }
    ends[2*num_inter+1].inf = 1;
    num_inter++;
  }
  args->num_inter = num_inter;

  if(!print_format)
  /* default print format */
  { print_format = (args->flags & (RATPOINTS_NO_CHECK | RATPOINTS_NO_Y))
                     ? "(%x : %z)\n" : "(%x : %y : %z)\n";
  }

  /* quiet implies not verbose */
  if(quiet) { args->flags &= ~RATPOINTS_VERBOSE; }

  return(0);
}

/* The contents of the file that path names, standard input for "-", as a
 * string: the list of the coefficients that the first argument @path stands
 * for.  The file is read to its end by fread into a buffer that doubles
 * when it is full, so that a pipe or a FIFO, whose size is known only at
 * its end, is read as well, and as the bytes it holds ("rb"), as an
 * argument holds them.  Error 12 when the file cannot be opened or read,
 * error 10 when there is no memory for the buffer, and error 11 when the
 * contents hold a zero byte, at which the scan of the list would stop as
 * at its end.  The string is writable (see scan_mpz); the caller frees
 * it. */
char *read_coeff_file(char *path)
{
  FILE *fp = stdin;
  char *buf = NULL;
  size_t size = 0; /* the bytes the buffer has */
  size_t len = 0;  /* the bytes read into it */

  if(strcmp(path, "-") != 0)
  { fp = fopen(path, "rb");
    if(fp == NULL) { error(12); }
  }
  for(;;) /* each round finds no buffer or one that fread has filled */
  { size_t want, got;
    char *b;

    if(size > SIZE_MAX/2) { error(10); }
    size = (size == 0) ? 4096 : 2*size;
    b = realloc(buf, size);
    if(b == NULL) { error(10); }
    buf = b;
    want = size - 1 - len; /* a byte is left for the zero at the end */
    got = fread(buf + len, 1, want, fp);
    len += got;
    if(got < want) { break; } /* the end of the file, or an error */
  }
  if(ferror(fp)) { error(12); }
  if(fp != stdin) { fclose(fp); }
  buf[len] = 0;
  if(memchr(buf, 0, len) != NULL) { error(11); }
  return(buf);
}

/* Read the integer that s starts with -- an optional sign and at least one
 * digit, ended by white space or by the end of s -- into x, and return a
 * pointer to what follows it; return NULL if s does not start with one.
 * White space is what isspace() counts as such in the C locale, in which
 * the program runs: spaces, tabs, line feeds, carriage returns, vertical
 * tabs and form feeds.  The digits are converted by gmp, in a time nearly
 * linear in their number (one multiplication by 10 per digit would take a
 * time quadratic in it); for that the character after them is replaced by
 * a zero for the call and then put back, so s must be writable. */
char *scan_mpz(char *s, mpz_t x)
{
  int neg = 0; /* flag for sign */

  if(*s == '-') { neg = 1; s++; }
  else if(*s == '+') { s++; }
  if(!('0' <= *s && *s <= '9')) { return NULL; }
  { char *e = s, save;

    while('0' <= *e && *e <= '9') { e++; }
    save = *e; *e = 0;
    mpz_set_str(tmp2, s, 10);
    *e = save; s = e;
  }
  if(*s != 0 && !isspace((unsigned char)*s)) { return NULL; }
  if(neg) { mpz_neg(tmp2, tmp2); }
  mpz_set(x, tmp2);
  return s;
}

/* Whether nothing but white space follows the number that ends at end:
 * a number on the command line may have white space before it (strtol and
 * strtod skip that) and after it, so that the carriage return that a
 * script with CRLF line ends leaves on the last argument of a line does
 * no harm. */
static int only_space_after(const char *end)
{
  while(isspace((unsigned char)*end)) { end++; }
  return(*end == 0);
}

/* Read the integer that is the whole of s, but for white space before and
 * after it, into x.  Returns 0 if s is not an integer or if the integer
 * does not fit a long. */
int scan_long(char *s, long *x)
{
  char *end;

  errno = 0;
  *x = strtol(s, &end, 10);
  return(end != s && errno == 0 && only_space_after(end));
}

/* Read the real number that is the whole of s, but for white space before
 * and after it, into x.  Returns 0 if s is not a number or if it is a NaN.
 * An infinity is accepted, since -l -inf and -u inf are interval ends that
 * bound nothing, and a number beyond the range of a double is read as one. */
int scan_double(char *s, double *x)
{
  char *end;

  *x = strtod(s, &end);
  return(end != s && !isnan(*x) && only_space_after(end));
}

/* The double the library is given for the end v of an interval of the
 * command line, x being the double nearest to v: for dir < 0, a lower end,
 * the largest double <= v, for dir > 0 the smallest double >= v, so that
 * the interval the library searches holds the one given.  Since x is the
 * nearest double, that is x or the double next to it outward; the loop
 * does not rely on it.  It stops at an infinity, which lies on the safe
 * side of every number. */
static double outward(double x, const mpq_t v, int dir)
{
  mpq_t t;

  mpq_init(t);
  while(isfinite(x))
  { int s;

    mpq_set_d(t, x);
    s = mpq_cmp(t, v);
    if((dir < 0) ? (s <= 0) : (s >= 0)) { break; }
    x = nextafter(x, (dir < 0) ? -HUGE_VAL : HUGE_VAL);
  }
  mpq_clear(t);
  return(x);
}

/* Read the end of a search interval that s is -- a number as scan_double
 * reads it, so with white space before and after it, and possibly infinite
 * -- into e, as the number it denotes: a decimal number, an integer or a
 * fraction with or without an exponent, as the rational number it is, so
 * that 1.6 is 8/5, which no double is, and a hexadecimal one as the
 * fraction with a power of 2 as denominator that it is.  Into d goes the
 * double the library is given for it (see outward): dir < 0 for a lower
 * end, dir > 0 for an upper one.  Returns 0 if s is not a number or if it
 * is a NaN.
 * Two kinds of number are not taken as they stand.  One beyond the range of
 * a double, which strtod reads as an infinity, is taken as an infinite end:
 * it bounds the same x = a/b of the search, which all lie within the range
 * of a long.  And one that strtod reads as 0 but is not 0, at most half the
 * least positive double in size, is taken as plus or minus that half: like
 * the number itself it lies strictly between 0 and every other x of the
 * search and has the same doubles next to it, while its exponent may be
 * too large to compute with.  So two ends of one of these kinds count as
 * equal when they are compared.  Every other number lies within the range
 * of the doubles, so that its exponent is bounded by that range and the
 * length of s, and it is computed as it is. */
int scan_end(char *s, int dir, exact_end *e, double *d)
{
  char *digits;
  double x;    /* the double nearest to the number */
  int neg = 0, base = 10;
  long n = 0;  /* the number of digits */
  long k = 0;  /* the number of them after the point */
  long ex = 0; /* the exponent, of 10 for base 10, of 2 for base 16 */
  mpz_t m;

  if(!scan_double(s, &x)) { return(0); }
  if(isinf(x)) { e->inf = (x > 0) ? 1 : -1; *d = x; return(1); }
  e->inf = 0;
  /* strtod has checked the syntax, and the number is finite: an optional
   * sign, then at least one digit with or without a point among them, after
   * 0x or 0X for base 16, and then an optional exponent, after e or E for
   * base 10 and after p or P for base 16, an optional sign and at least one
   * decimal digit */
  while(isspace((unsigned char)*s)) { s++; }
  if(*s == '-') { neg = 1; s++; }
  else if(*s == '+') { s++; }
  if(s[0] == '0' && (s[1] == 'x' || s[1] == 'X')) { base = 16; s += 2; }
  digits = malloc(strlen(s) + 1);
  if(digits == NULL) { error(10); }
  { int point = 0; /* whether the point has been passed */

    for( ; ; s++)
    { if(*s == '.') { point = 1; }
      else if((base == 10) ? isdigit((unsigned char)*s)
                           : isxdigit((unsigned char)*s))
      { digits[n++] = *s;
        if(point) { k++; }
      }
      else { break; }
    }
  }
  digits[n] = 0;
  if(*s == 'e' || *s == 'E' || *s == 'p' || *s == 'P')
  { int eneg = 0;

    s++;
    if(*s == '-') { eneg = 1; s++; }
    else if(*s == '+') { s++; }
    /* an exponent beyond LONG_MAX/20 stays there, so that nothing
     * overflows: the number is then beyond the range of the doubles or 0,
     * and its exponent is not used */
    for( ; isdigit((unsigned char)*s); s++)
    { if(ex < LONG_MAX/20) { ex = 10*ex + (*s - '0'); } }
    if(eneg) { ex = -ex; }
  }
  mpz_init(m);
  mpz_set_str(m, digits, base);
  free(digits);
  if(mpz_sgn(m) == 0) { mpq_set_ui(e->q, 0, 1); }
  else if(x == 0)
  { mpq_set_d(e->q, nextafter(0.0, 1.0));
    mpq_div_2exp(e->q, e->q, 1);
  }
  else if(base == 16)
  { long t = ex - 4*k; /* the number is m 2^t */

    mpq_set_z(e->q, m);
    if(t >= 0) { mpq_mul_2exp(e->q, e->q, (unsigned long)t); }
    else { mpq_div_2exp(e->q, e->q, (unsigned long)(-t)); }
  }
  else
  { long t = ex - k; /* the number is m 10^t */
    mpz_t p;

    mpz_init(p);
    mpz_ui_pow_ui(p, 10, (unsigned long)((t >= 0) ? t : -t));
    if(t >= 0) { mpz_mul(m, m, p); mpq_set_z(e->q, m); }
    else
    { mpq_set_num(e->q, m); mpq_set_den(e->q, p);
      mpq_canonicalize(e->q);
    }
    mpz_clear(p);
  }
  if(neg) { mpq_neg(e->q, e->q); }
  mpz_clear(m);
  *d = outward(x, e->q, dir);
  return(1);
}

/* The library takes the intervals it is given as they stand, ends included,
 * and wants them increasing and disjoint, each ending below the start of
 * the next.  The doubles it gets for the ends of the command line lie
 * outward of them, and those of two intervals may meet or overlap although
 * the intervals do not: 0.3333333333333333 and 0.33333333333333337 lie on
 * either side of 1/3, and the double nearest to 1/3 lies outward of both.
 * Such intervals are given to the library as one, the smallest that holds
 * them both; it then also searches the x between them, which process()
 * passes over. */
void join_intervals(ratpoints_args *args)
{
  ratpoints_interval *iv = args->domain;
  long i, n = 0; /* iv[n] is the interval the next one may be joined to */

  if(args->num_inter <= 0) { return; }
  for(i = 1; i < args->num_inter; i++)
  { if(iv[n].up >= iv[i].low)
    { if(iv[i].low < iv[n].low) { iv[n].low = iv[i].low; }
      if(iv[i].up > iv[n].up) { iv[n].up = iv[i].up; }
    }
    else { n++; iv[n] = iv[i]; }
  }
  args->num_inter = n + 1;
}


/**************************************************************************
 * output routines                                                        *
 **************************************************************************/

/* Print a polynomial with mpz_t coefficients. */
void print_poly(mpz_t *coeffs, long degree)
{
  int flag = 0; /* 0 if at beginning */
  long i;
  char *s;

  for(i = degree; i >= 0; i--)
  { mpz_set(tmp, coeffs[i]);
    if(mpz_cmp_si(tmp, 0) != 0)
    { if(mpz_cmp_si(tmp, 0) > 0)
      { printf(flag ? " + " : ""); }
      else
      { printf(flag ? " - " : "- ");
        mpz_neg(tmp, tmp);
      }
      flag = 1;
      switch(i)
      { case 0: s = mpz_get_str((char *) 0, 10, tmp);
                printf("%s", s); free(s); break;
        case 1: if(mpz_cmp_si(tmp, 1) == 0)
                { printf("x"); }
                else
                { s = mpz_get_str((char *) 0, 10, tmp);
                  printf("%s x", s); free(s);
                }
                break;
        default: if(mpz_cmp_si(tmp, 1) == 0)
                 { printf("x^%ld", i); }
                 else
                 { s = mpz_get_str((char *) 0, 10, tmp);
                   printf("%s x^%ld", s, i); free(s);
                 }
                 break;
  } } }
  printf("\n");
  fflush(stdout);
}

/* Print a string, recognizing \t, \n, \%, \\; a backslash before
 * another character or at the end of the string is printed as it is. */
void print_string(char *str)
{
  if(str)
  { while(*str)
    { char c = *str++;
      if(c == '\\')
      { c = *str++;
        switch(c)
        { case 0: putchar('\\'); return;
          case 't': printf("\t"); break;
          case 'n': printf("\n"); break;
          case '\\': putchar('\\'); break;
          case '%': putchar('%'); break;
          default: putchar('\\'); putchar(c); break;
      } }
      else putchar(c);
} } }


/* Print message number n. */
void message(long n, long total, ratpoints_args *args)
{
  switch(n)
  { case 0: printf("\n%s\n", RATPOINTS_VERSION);
            break;
    case 1: printf("\n%s\n%s", RATPOINTS_VERSION, usage_str);
            break;
    case 2: if(args->flags & (RATPOINTS_NO_CHECK | RATPOINTS_NO_Y))
            { printf("\n%ld rational point pairs found.\n\n", total); }
            else
            { printf("\n%ld rational points found.\n\n", total); }
            break;
    case 3: printf("Search region:\n  ");
            { long i;
              for(i = 0; i < args->num_inter; i++)
              { if(i) { printf(" U "); }
                printf("[%f, %f]", args->domain[i].low, args->domain[i].up);
            } }
            printf("\n");
            break;
    case 4: printf("%ld moduli used for first stage of sieving,\n",
                   args->sp1_used);
            printf("%ld moduli used for both stages of sieving together,\n",
                   args->sp2_used);
            printf("%ld further primes used in the third stage.\n",
                   args->sp3_used - args->sp2_used);
            break;
    case 5: /* the polynomial, or from the degree RATPOINTS_PRINT_DEGREE on its
             * degree and the number of bits of its largest coefficient */
            { long d = args->degree, k; /* d: the leading zeros dropped */

              while(d > 0 && mpz_cmp_si(args->cof[d], 0) == 0) { d--; }
              if(d >= RATPOINTS_PRINT_DEGREE)
              { unsigned long bits = 0;

                for(k = 0; k <= d; k++)
                { unsigned long b = mpz_sizeinbase(args->cof[k], 2);

                  if(b > bits) { bits = b; }
                }
                printf("\nCurve equation is  y^2 = f(x), where f has degree %ld"
                       " and coefficients of at most %lu bits\n\n", d, bits);
                break;
            } }
            printf("\nCurve equation is  y^2 = ");
            print_poly(args->cof, args->degree);
            printf("\n");
            break;
    case 6: printf("max. Height = %ld\n", args->height);
            break;
    case 7: if(args->flags & RATPOINTS_REVERSED)
            { printf("Polynomial was reversed for better performance.\n"); }
            if(args->flags & RATPOINTS_USE_SQUARES)
            { printf("(Reversed) polynomial is +-monic of odd degree:\n");
              printf("  could restrict denominators to squares.\n");
            }
            if(args->flags & RATPOINTS_USE_SQUARES1)
            { printf("(Reversed) polynomial has odd degree:\n");
              printf("  could restrict denominators essentially to squares.\n");
            }
            if(args->flags & RATPOINTS_NO_JACOBI)
            { printf("Jacobi symbol test was not used.\n"); }
            if(args->flags & RATPOINTS_NO_CHECK)
            { printf("Points were not checked exactly:\n");
              printf("   some of the printed x-coordinates may not give points.\n");
            }
            break;
    case 8: printf("Search intervals:\n");
            { long i;
              for(i = 0; i < args->num_inter; i++)
              { printf("[%lf, %lf]", args->domain[i].low, args->domain[i].up);
                if(i < args->num_inter -1) { printf(" U "); }
              }
              printf("\n");
            }
            break;
  }
  fflush(stdout);
}

/* Print error message number n and exit. */
void error(long n)
{
  switch(n)
  { case 3: printf("\nToo many coefficients.\n\n"); break;
    case 4: printf("\nIncorrect height argument.\n\n"); break;
    case 5: printf("\nThe polynomial must have degree at least 1.\n\n"); break;
    case 6: printf("\nWrong syntax for optional arguments:\n\n");
    case 2: printf("\n%s\n%s", RATPOINTS_VERSION, usage_str); break;
    case 7: printf("\nIncorrect interval arguments (not numbers, ");
            printf("not alternating, or not ordered).\n\n");
            break;
    case 8: printf("\nPolynomial is not square-free.\n\n"); break;
    case 9: printf("\nBug no. 1 - please report!\n\n"); break;
    case 10: printf("\nNot enough memory.\n\n"); break;
    case 11: printf("\nIncorrect coefficients (not integers separated by ");
             printf("blanks).\n\n");
             break;
    case 12: printf("\nCannot read the file of the coefficients.\n\n"); break;
  }
  exit(exit_status(n));
}

/* The status to exit with, given the status n the program ends with:
 * standard output is flushed, and when a write to it has failed, now or
 * before (on a full disk, say, or with standard output closed), its reader
 * has not seen all of it, an error message included, so the program says so
 * on standard error and exits with status 13 instead.  The writes are not
 * checked while the search runs; a reader that closes a pipe early ends the
 * program by SIGPIPE at the write that follows. */
int exit_status(int n)
{
  if(fflush(stdout) != 0 || ferror(stdout))
  { fprintf(stderr, "\nError writing to standard output.\n\n");
    return(13);
  }
  return(n);
}
