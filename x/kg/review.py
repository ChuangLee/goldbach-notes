"""Render small, asymmetric briefs for a fresh agent and keep the disagreement.

The brief is a convenience for its sender. File access and conversation
isolation are controlled by the caller. This module never spawns an agent.
"""
from pathlib import Path
import json
import sys

CARDS=Path(__file__).with_name('reviews.jsonl')
ROLES={
    'invent':('question','独立提出自己最愿意试的一条规律和会改变方向的现场。可另造对象。'),
    'prior':('claim','联网查别名、同构与更强定理。逐项读原文，代入量词、归一化和资源。区分直接推论、剩余问题和待查，给出处与会改变判断的反例。'),
    'attack':('claim','独立反驳。先攻击量词与退化输入，再给自己的推演。若小命题太弱，可提出更强的可检验替代。'),
    'transfer':('test','自己定留题、旧方法和成本单位。先交输入与真值承诺，待收到答案再核对。报告改了哪个决定及何时不值得。')
}


def brief(card,role):
    if role in ROLES:
        key,task=ROLES[role]
        if not isinstance(card.get(key),str) or not card[key].strip():
            raise ValueError('missing '+key)
        return dict(role=role,task=task,input=card[key],
                    record='注明已见材料、首处冲突、可复查的读数或定位、下一次变异。')
    if role!='fuse':
        raise ValueError('expected invent, prior, attack, transfer or fuse')
    return card


def main(args):
    if args and args[0]=='-':
        if len(args)!=2:
            raise ValueError('review - requires one role')
        return brief(json.load(sys.stdin),args[1])
    cards=list(map(json.loads,CARDS.read_text().splitlines()))
    if not args:
        return [dict(id=c['id'],change=c['change'],next=c['next']) for c in cards]
    if len(args)>2:
        raise ValueError('review ID [role]')
    for c in cards:
        if c['id']==args[0]:
            return brief(c,args[1] if len(args)==2 else 'fuse')
    raise ValueError('unknown card '+args[0])
