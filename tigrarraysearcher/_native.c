#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <stdint.h>
#include <math.h>
#include <stdlib.h>

/* The compiler must not reassociate/fuse floating operations. The Python
 * oracle uses the same libm log2 and binary64 additions in this exact order. */
static PyObject *solve_dag(PyObject *self, PyObject *args) {
    PyObject *objects[6];
    Py_buffer buffers[6] = {{0}};
    double period, empty;
    PyObject *answer = NULL, *indices = NULL;
    double *values = NULL;
    Py_ssize_t *previous = NULL;
    if (!PyArg_ParseTuple(args,"OOOOOOdd", &objects[0],&objects[1],&objects[2],
                          &objects[3],&objects[4],&objects[5],&period,&empty)) return NULL;
    for (int k=0;k<6;k++) {
        if (PyObject_GetBuffer(objects[k],&buffers[k],PyBUF_SIMPLE)<0) goto cleanup;
    }
    Py_ssize_t n=buffers[0].len/(Py_ssize_t)sizeof(int64_t);
    if (buffers[0].len != n*8 || buffers[1].len != n*8 || buffers[2].len != n*8 ||
        buffers[3].len != n*11*8 || buffers[4].len != n*8 || buffers[5].len != n*8 ||
        !isfinite(period) || period<=0) {
        PyErr_SetString(PyExc_ValueError,"Invalid native DAG buffers or period"); goto cleanup;
    }
    const int64_t *starts=buffers[0].buf,*ends=buffers[1].buf;
    const double *scores=buffers[2].buf,*short_edges=buffers[3].buf,
                 *initial=buffers[4].buf,*suffix=buffers[5].buf;
    values=PyMem_Malloc((n?n:1)*sizeof(double));
    previous=PyMem_Malloc((n?n:1)*sizeof(Py_ssize_t));
    if (!values || !previous) { PyErr_NoMemory(); goto cleanup; }
    double final=empty; Py_ssize_t last=-1;
    Py_BEGIN_ALLOW_THREADS
    for (Py_ssize_t i=0;i<n;i++) {
        double best=initial[i]; Py_ssize_t predecessor=-1;
        for (Py_ssize_t j=0;j<i;j++) {
            if (ends[j]>starts[i]) continue;
            int64_t gap=starts[i]-ends[j];
            double edge=(gap<=10)?short_edges[i*11+gap]:-log2(1.0+(double)gap/period);
            double value=(values[j]+scores[i])+edge;
            if (value>best+1e-10) {best=value;predecessor=j;}
        }
        values[i]=best; previous[i]=predecessor;
    }
    for (Py_ssize_t i=0;i<n;i++) {
        double value=values[i]+suffix[i];
        if (value>final+1e-10) {final=value;last=i;}
    }
    Py_END_ALLOW_THREADS
    Py_ssize_t count=0;
    for (Py_ssize_t i=last;i>=0;i=previous[i]) count++;
    indices=PyList_New(count);
    if (!indices) goto cleanup;
    for (Py_ssize_t i=last;i>=0;i=previous[i]) {
        PyObject *index=PyLong_FromSsize_t(i);
        if (!index) goto cleanup;
        PyList_SET_ITEM(indices,--count,index);
    }
    answer=Py_BuildValue("Od",indices,final);
cleanup:
    Py_XDECREF(indices);PyMem_Free(values);PyMem_Free(previous);
    for (int k=0;k<6;k++) if (buffers[k].obj) PyBuffer_Release(&buffers[k]);
    return answer;
}

static int base_code(unsigned char c) {
    switch(c) {case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:return -1;}
}
static int word_code(const unsigned char *s,int n) {
    int code=0;
    for(int i=0;i<n;i++) {int b=base_code(s[i]);if(b<0)return -1;code=(code<<2)|b;}
    return code;
}
static int mismatch_code(int a,int b,int width) {
    int changes=0;
    for(int i=0;i<width;i++,a>>=2,b>>=2)changes+=((a&3)!=(b&3));
    return changes;
}

/* Enumerate every spatial pair once, then index every compatible learned
 * family. No arm cap, candidate cap, or heuristic rejection is introduced. */
static PyObject *index_pairs(PyObject *self, PyObject *args) {
    const unsigned char *seq;Py_ssize_t length;
    PyObject *hits_object,*result=NULL;Py_buffer hits_buffer={0};
    Py_ssize_t *at=NULL;
    if(!PyArg_ParseTuple(args,"y#O",&seq,&length,&hits_object))return NULL;
    if(PyObject_GetBuffer(hits_object,&hits_buffer,PyBUF_SIMPLE)<0)return NULL;
    Py_ssize_t count=hits_buffer.len/24;
    const int64_t *hits=hits_buffer.buf;
    if(hits_buffer.len!=count*24 || length>PY_SSIZE_T_MAX/3-1) {
        PyErr_SetString(PyExc_ValueError,"Invalid hit buffer");goto cleanup_pairs;
    }
    at=PyMem_Malloc((length+1)*3*sizeof(Py_ssize_t));
    if(!at){PyErr_NoMemory();goto cleanup_pairs;}
    for(Py_ssize_t i=0;i<(length+1)*3;i++)at[i]=-1;
    for(Py_ssize_t i=0;i<count;i++) {
        int64_t start=hits[3*i],end=hits[3*i+1],spacer=hits[3*i+2];
        if(start<0 || end>length || spacer<8 || spacer>10 || end-start!=spacer+5 ||
           word_code(seq+start,3)<0 || word_code(seq+end-2,2)<0) {
            PyErr_SetString(PyExc_ValueError,"Invalid boxed hit");goto cleanup_pairs;
        }
        at[start*3+spacer-8]=i;
    }
    result=PyList_New(0);
    if(!result)goto cleanup_pairs;
    for(Py_ssize_t i=0;i<count;i++) {
        int64_t left=hits[3*i],first_end=hits[3*i+1],first_spacer=hits[3*i+2];
        int c1=word_code(seq+left,3),d1=word_code(seq+first_end-2,2);
        for(int64_t start=first_end;start<=first_end+15 && start<=length;start++) {
            for(int spacer=8;spacer<=10;spacer++) {
                Py_ssize_t j=at[start*3+spacer-8];if(j<0)continue;
                int64_t right=hits[3*j+1],limit=left<(length-right)?left:(length-right);
                int c2=word_code(seq+start,3),d2=word_code(seq+right-2,2);
                int arm=0,misses=0,wc=0,gu=0,unknown=0;
                for(int64_t k=1;k<=limit;k++) {
                    int a=base_code(seq[left-k]),b=base_code(seq[right+k-1]);
                    int known=(a>=0 && b>=0),canonical=known && ((a^b)==3);
                    int wobble=known && ((a==2 && b==3)||(a==3 && b==2));
                    if(!canonical && !wobble){if(misses==1)break;misses++;}
                    wc+=canonical;gu+=wobble;unknown+=!known;arm=(int)k;
                }
                int indel=(first_spacer!=9 || spacer!=9);
                if(arm<5 || (indel && arm<13))continue;
                if(arm<8 && (c1!=c2 || d1!=d2))continue;
                double support=(wc+0.75*gu)/arm,wc_fraction=(double)wc/arm;
                for(int c=0;c<64;c++) {
                    if(mismatch_code(c,c1,3)>1 || mismatch_code(c,c2,3)>1)continue;
                    for(int d=0;d<16;d++) {
                        if(mismatch_code(d,d1,2)>1 || mismatch_code(d,d2,2)>1)continue;
                        int changed=(c!=c1 || c!=c2 || d!=d1 || d!=d2);
                        int doubled=((c!=c1 && d!=d1)||(c!=c2 && d!=d2));
                        int required=(indel||doubled)?13:changed?8:5;
                        if(arm<required)continue;
                        PyObject *row=Py_BuildValue("(iinniddii)",c,d,i,j,arm,support,wc_fraction,unknown,misses);
                        if(!row || PyList_Append(result,row)<0){Py_XDECREF(row);Py_CLEAR(result);goto cleanup_pairs;}
                        Py_DECREF(row);
                    }
                }
            }
        }
    }
cleanup_pairs:
    PyMem_Free(at);if(hits_buffer.obj)PyBuffer_Release(&hits_buffer);
    return result;
}

static int compare_positions(const void *a,const void *b) {
    Py_ssize_t x=*(const Py_ssize_t*)a,y=*(const Py_ssize_t*)b;
    return (x>y)-(x<y);
}
static Py_ssize_t lower_bound(const Py_ssize_t *p,Py_ssize_t count,Py_ssize_t x) {
    Py_ssize_t lo=0,hi=count;
    while(lo<hi){Py_ssize_t mid=lo+(hi-lo)/2;if(p[mid]<x)lo=mid+1;else hi=mid;}
    return lo;
}
static double pair_score(unsigned char a,unsigned char b) {
    int x=base_code(a),y=base_code(b);
    if(x<0 || y<0)return 0.0;
    if((x^y)==3)return 1.0;
    return ((x==2 && y==3)||(x==3 && y==2))?0.75:0.0;
}

/* Scalar seed enumeration translated literally from the Python oracle. Rows
 * stay in word-insertion, left-position, right-position, inner, B, A order.
 * Python retains its own round() and ordered winner dictionary. */
static PyObject *seed_candidates(PyObject *self,PyObject *args) {
    const unsigned char *seq;Py_ssize_t n;
    int k,min_sp,max_sp,internal_max,arm_min,arm_max,wobble,only,rescue;
    double pair_min;PyObject *c_obj,*d_obj,*result=NULL;
    int *words=NULL,*order=NULL,*counts=NULL;
    Py_ssize_t *offsets=NULL,*cursor=NULL,*positions=NULL,*partners=NULL;
    if(!PyArg_ParseTuple(args,"y#iiiiiidpppOO",&seq,&n,&k,&min_sp,&max_sp,&internal_max,
                         &arm_min,&arm_max,&pair_min,&wobble,&only,&rescue,&c_obj,&d_obj))return NULL;
    if(k!=3 && k!=4){PyErr_SetString(PyExc_ValueError,"Unsupported native seed width");return NULL;}
    int consensus=c_obj!=Py_None;
    const unsigned char *expected_c=NULL,*expected_d=NULL;
    if(consensus) {
        if(!PyBytes_Check(c_obj)||!PyBytes_Check(d_obj)||PyBytes_Size(c_obj)!=3||PyBytes_Size(d_obj)!=2){
            PyErr_SetString(PyExc_ValueError,"Invalid consensus boxes");return NULL;}
        expected_c=(unsigned char*)PyBytes_AsString(c_obj);expected_d=(unsigned char*)PyBytes_AsString(d_obj);
    }
    if(n<k)return PyList_New(0);
    int width=1<<(2*k),order_count=0;
    words=PyMem_Malloc(n*sizeof(int));order=PyMem_Malloc(width*sizeof(int));counts=PyMem_Calloc(width,sizeof(int));
    offsets=PyMem_Malloc((width+1)*sizeof(Py_ssize_t));cursor=PyMem_Malloc(width*sizeof(Py_ssize_t));
    positions=PyMem_Malloc(n*sizeof(Py_ssize_t));partners=PyMem_Malloc(n*sizeof(Py_ssize_t));
    if(!words||!order||!counts||!offsets||!cursor||!positions||!partners){PyErr_NoMemory();goto cleanup_seeds;}
    for(Py_ssize_t p=0;p<=n-k;p++) {
        int code=word_code(seq+p,k),mask=0;
        if(code>=0)for(int j=0;j<k;j++)mask|=1<<base_code(seq[p+j]);
        if(code<0 || (mask&(mask-1))==0){words[p]=-1;continue;}
        words[p]=code;if(counts[code]==0)order[order_count++]=code;counts[code]++;
    }
    offsets[0]=0;
    for(int w=0;w<width;w++){offsets[w+1]=offsets[w]+counts[w];cursor[w]=offsets[w];}
    for(Py_ssize_t p=0;p<=n-k;p++)if(words[p]>=0)positions[cursor[words[p]]++]=p;
    result=PyList_New(0);if(!result)goto cleanup_seeds;
    int min_loop=10+2*min_sp,max_loop=10+2*max_sp+internal_max;
    for(int windex=0;windex<order_count;windex++) {
        int w=order[windex],opposite=0,value=w;
        for(int i=0;i<k;i++,value>>=2)opposite=(opposite<<2)|(3-(value&3));
        int seed_words[5],seed_count=0;
        if(k==4 && wobble) {
            if(!only)seed_words[seed_count++]=opposite;
            for(int i=0;i<k;i++){int shift=2*(k-i-1),base=(opposite>>shift)&3;
                if(base==0 || base==1)seed_words[seed_count++]=opposite^(2<<shift);}
        } else seed_words[seed_count++]=opposite;
        Py_ssize_t partner_count=0;
        for(int sw=0;sw<seed_count;sw++)for(Py_ssize_t p=offsets[seed_words[sw]];p<offsets[seed_words[sw]+1];p++)partners[partner_count++]=positions[p];
        if(!partner_count)continue;
        qsort(partners,partner_count,sizeof(Py_ssize_t),compare_positions);
        for(Py_ssize_t lp=offsets[w];lp<offsets[w+1];lp++) {
            Py_ssize_t left=positions[lp];
            Py_ssize_t lo=lower_bound(partners,partner_count,left+k+min_loop),hi=lower_bound(partners,partner_count,left+k+max_loop+2*arm_max+1);
            for(Py_ssize_t rp=lo;rp<hi;rp++) {
                Py_ssize_t right=partners[rp];double seed_score=0.0;
                for(int i=0;i<k;i++)seed_score+=pair_score(seq[left+i],seq[right+k-i-1]);
                int outer=0,misses=0,best_outer=0;double outer_score=0.0,best_score=0.0;
                while(outer+k<arm_max && left-outer>0 && right+k+outer<n) {
                    double v=pair_score(seq[left-outer-1],seq[right+k+outer]);
                    misses+=(v==0.0);if(misses>1)break;
                    outer++;outer_score+=v;
                    if(v!=0.0 && outer_score-0.7*outer>best_score-0.7*best_outer){best_outer=outer;best_score=outer_score;}
                }
                outer=best_outer;outer_score=best_score;
                double inner_score=0.0;int inner_misses=0;
                for(int inner=0;inner<=arm_max-k-outer;inner++) {
                    int arm=k+outer+inner;Py_ssize_t c1=left+k+inner,rstart=right-inner,d2=rstart-2;
                    if(rstart-c1<min_loop)break;
                    if(inner){double v=pair_score(seq[c1-1],seq[rstart]);inner_score+=v;inner_misses+=(v==0.0);if(inner_misses>1)break;}
                    double support=((seed_score+outer_score)+inner_score)/arm;
                    if(arm<arm_min || support<pair_min || (arm<6 && support<0.95))continue;
                    int cbox=word_code(seq+c1,3),dbox=word_code(seq+d2,2),outside=0;
                    if(cbox<0 || dbox<0)continue;
                    if(!consensus){int diversity=0;for(int j=0;j<3;j++)diversity|=1<<base_code(seq[c1+j]);for(int j=0;j<2;j++)diversity|=1<<base_code(seq[d2+j]);
                        int distinct=0;for(int j=0;j<4;j++)distinct+=(diversity>>j)&1;if(distinct<3)continue;
                    } else {for(int j=0;j<2;j++)outside+=(seq[c1+j]!=expected_c[j])+(seq[d2+j]!=expected_d[j]);if(outside>1)continue;}
                    for(int sb=min_sp;sb<=max_sp;sb++) {
                        Py_ssize_t c2=d2-sb-3;if(c2<c1+3+min_sp+2)continue;
                        int c_changes=outside;
                        if(consensus){for(int j=0;j<2;j++)c_changes+=(seq[c2+j]!=expected_c[j]);if(c_changes>1)continue;}
                        else if(seq[c2]!=seq[c1] || seq[c2+1]!=seq[c1+1])continue;
                        for(int sa=min_sp;sa<=max_sp;sa++) {
                            Py_ssize_t d1=c1+3+sa;int internal=(int)(c2-d1-2);if(internal<0 || internal>internal_max)continue;
                            int changes=0;
                            if(consensus){changes=c_changes;for(int j=0;j<2;j++)changes+=(seq[d1+j]!=expected_d[j]);
                                if(changes>1 || (changes && (arm<7 || support<0.95)))continue;
                            } else {for(int j=0;j<2;j++)changes+=(seq[d1+j]!=seq[d2+j]);
                                if(changes && (!rescue || changes>1 || arm<8 || support<0.95))continue;}
                            Py_ssize_t start=left-outer,end=right+k+outer;
                            double score=((support+(arm<10?arm:10)*0.025)-abs(sa-sb)*0.015)-changes*0.08;
                            PyObject *row=Py_BuildValue("(nnnnnnnndidd)",start,end,c1,d1,c2,d2,rstart,(Py_ssize_t)arm,support,changes,seed_score,score);
                            if(!row || PyList_Append(result,row)<0){Py_XDECREF(row);Py_CLEAR(result);goto cleanup_seeds;}
                            Py_DECREF(row);
                        }
                    }
                }
            }
        }
    }
cleanup_seeds:
    PyMem_Free(words);PyMem_Free(order);PyMem_Free(counts);PyMem_Free(offsets);PyMem_Free(cursor);PyMem_Free(positions);PyMem_Free(partners);
    return result;
}

static PyMethodDef methods[]={
    {"solve_dag",solve_dag,METH_VARARGS,"Exact additive conditional DAG arithmetic."},
    {"index_pairs",index_pairs,METH_VARARGS,"Index admissible paired-arm geometry by every compatible family."},
    {"seed_candidates",seed_candidates,METH_VARARGS,"Scalar seed enumeration with unchanged traversal order."},
    {NULL,NULL,0,NULL}
};
static struct PyModuleDef module={PyModuleDef_HEAD_INIT,"_native",NULL,-1,methods};
PyMODINIT_FUNC PyInit__native(void) {return PyModule_Create(&module);}
